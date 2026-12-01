// gcc -O2 vcf_reader.c -o vcf_reader -lz -pthread
//
// Zygosity counts per sample from a VCF (plain or gzipped). With -t N, BGZF files are decompressed with N threads.
// Only biallelic SNPs in the non-PAR region of chrX are used. With -p, only FILTER = PASS or "." records.
// Each site is polarized so that allele 0 is the most frequent one in the file (multi-sample files only).
#define _GNU_SOURCE
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <ctype.h>
#include <unistd.h>
#include <pthread.h>
#include <zlib.h>

// Non-PAR region shared by hg19 (2699521-154931043) and hg38 (2781480-155701382)
#define NONPAR_START 2781480L
#define NONPAR_END   154931043L

typedef struct {
    double z, o, t, n;            // 0/0, 0/1|1/0, 1/1, missing
} SampleCounts;

static void die(const char *msg) {
    fprintf(stderr, "%s\n", msg);
    exit(2);
}

#define BGZF_MAX 65536            // maximum size of a BGZF block, compressed or not
#define BLOCKS_PER_THREAD 16

typedef struct {
    unsigned char in[BGZF_MAX];   // whole compressed block (header + deflate data + CRC32 + ISIZE)
    size_t in_len;
    char out[BGZF_MAX];
    size_t out_len;
    int ok;
} Block;

// Decompressed bytes of the file, read sequentially (gzread) or by batches of BGZF blocks in parallel
typedef struct {
    gzFile gz;
    FILE *fp;
    int threads, n_blocks;
    Block *blocks;
    char *data;
    size_t len, pos, cap;
} Reader;

typedef struct {
    Block *blocks;
    int n, first, step;
} Job;

static void inflate_block(Block *b, z_stream *z) {
    const unsigned char *p = b->in, *t = b->in + b->in_len - 8;
    size_t header = 12 + (p[10] | p[11] << 8);
    unsigned long crc = t[0] | t[1] << 8 | t[2] << 16 | (unsigned long)t[3] << 24;
    size_t isize = t[4] | t[5] << 8 | t[6] << 16 | (size_t)t[7] << 24;
    b->ok = 0;
    if (b->in_len < header + 8 || isize > BGZF_MAX || inflateReset(z) != Z_OK) return;
    z->next_in = (Bytef *)p + header;
    z->avail_in = (uInt)(b->in_len - header - 8);
    z->next_out = (Bytef *)b->out;
    z->avail_out = BGZF_MAX;
    int r = inflate(z, Z_FINISH);
    b->out_len = BGZF_MAX - z->avail_out;
    b->ok = r == Z_STREAM_END && b->out_len == isize && crc32(0, (Bytef *)b->out, (uInt)b->out_len) == crc;
}

static void *inflate_worker(void *arg) {
    Job *j = arg;
    z_stream z = {0};
    if (inflateInit2(&z, -15) != Z_OK) return NULL;  // blocks stay !ok
    for (int i = j->first; i < j->n; i += j->step) inflate_block(&j->blocks[i], &z);
    inflateEnd(&z);
    return NULL;
}

// Reads the next BGZF block (header fields: gzip magic, FEXTRA, subfield BC with BSIZE). Returns 0 at end of file.
static int read_block(FILE *fp, Block *b) {
    unsigned char *p = b->in;
    size_t n = fread(p, 1, 12, fp);
    if (n == 0) return 0;
    if (n < 12 || p[0] != 31 || p[1] != 139 || !(p[3] & 4)) die("Corrupt BGZF block");
    size_t xlen = p[10] | p[11] << 8, bsize = 0;
    if (12 + xlen > BGZF_MAX || fread(p + 12, 1, xlen, fp) != xlen) die("Corrupt BGZF block");
    for (size_t i = 12; i + 4 <= 12 + xlen; i += 4 + (p[i+2] | p[i+3] << 8))
        if (p[i] == 'B' && p[i+1] == 'C') bsize = (p[i+4] | p[i+5] << 8) + 1;
    if (bsize < 12 + xlen + 8 || bsize > BGZF_MAX) die("Corrupt BGZF block");
    if (fread(p + 12 + xlen, 1, bsize - 12 - xlen, fp) != bsize - 12 - xlen) die("Truncated BGZF file");
    b->in_len = bsize;
    return 1;
}

// Replaces r->data with the next decompressed bytes. Returns 0 at end of file.
static int refill(Reader *r) {
    r->pos = r->len = 0;
    if (!r->fp) {
        int n = gzread(r->gz, r->data, (unsigned)r->cap);
        if (n < 0) die("Error decompressing VCF file");
        r->len = (size_t)n;
        return n > 0;
    }
    int n = 0;
    while (n < r->n_blocks && read_block(r->fp, &r->blocks[n])) n++;
    if (n == 0) return 0;
    pthread_t tid[r->threads];
    Job jobs[r->threads];
    for (int i = 0; i < r->threads; i++) {
        jobs[i] = (Job){r->blocks, n, i, r->threads};
        if (pthread_create(&tid[i], NULL, inflate_worker, &jobs[i])) die("Cannot create thread");
    }
    for (int i = 0; i < r->threads; i++) pthread_join(tid[i], NULL);
    for (int i = 0; i < n; i++) {
        if (!r->blocks[i].ok) die("Corrupt BGZF block");
        memcpy(r->data + r->len, r->blocks[i].out, r->blocks[i].out_len);
        r->len += r->blocks[i].out_len;
    }
    return 1;
}

// Parallel decompression only for BGZF files (gzip with the BC extra subfield); gzread for the rest,
// which also reads gzip and uncompressed files.
static void reader_open(Reader *r, const char *path, int threads) {
    memset(r, 0, sizeof *r);
    FILE *fp = fopen(path, "rb");
    if (!fp) die("Cannot open VCF file");
    unsigned char h[14];
    int bgzf = fread(h, 1, 14, fp) == 14 && h[0] == 31 && h[1] == 139 && (h[3] & 4) && h[12] == 'B' && h[13] == 'C';
    if (bgzf && threads > 1) {
        rewind(fp);
        r->fp = fp;
        r->threads = threads;
        r->n_blocks = threads * BLOCKS_PER_THREAD;
        r->blocks = malloc(r->n_blocks * sizeof(Block));
        r->cap = (size_t)r->n_blocks * BGZF_MAX;
    } else {
        fclose(fp);
        if (!(r->gz = gzopen(path, "rb"))) die("Cannot open VCF file");
        r->cap = 1 << 20;
    }
    if (!(r->data = malloc(r->cap)) || (r->fp && !r->blocks)) die("OOM");
}

static void reader_close(Reader *r) {
    if (r->fp) fclose(r->fp); else gzclose(r->gz);
    free(r->blocks);
    free(r->data);
}

// Reads a whole line (any length) into *buf, growing it as needed, and strips the line ending.
// Returns 0 at end of file.
static int read_line(Reader *r, char **buf, size_t *cap) {
    size_t len = 0;
    int found = 0;
    while (!found && (r->pos < r->len || refill(r))) {
        char *s = r->data + r->pos, *nl = memchr(s, '\n', r->len - r->pos);
        size_t n = nl ? (size_t)(nl - s) : r->len - r->pos;
        while (len + n + 1 > *cap) {
            *cap *= 2;
            if (!(*buf = realloc(*buf, *cap))) die("OOM");
        }
        memcpy(*buf + len, s, n);
        len += n;
        r->pos += n + (nl != NULL);
        found = nl != NULL;
    }
    (*buf)[len] = '\0';
    if (len > 0 && (*buf)[len-1] == '\r') (*buf)[--len] = '\0';
    return found || len > 0;
}

static int split_tab(char *line, char **cols, int max_cols) {
    int n = 0;
    char *p = line;
    while (n < max_cols) {
        cols[n++] = p;
        char *t = strchr(p, '\t');
        if (!t) break;
        *t = '\0';
        p = t + 1;
    }
    return n;
}

static int is_base(const char *s) {
    return s[0] && !s[1] && strchr("ACGT", toupper((unsigned char)s[0]));
}

// Genotype code of a sample field ("GT[:...]"): 0 = 0/0, 1 = het, 2 = 1/1, -1 = missing.
// Haploid calls (hemizygous males) are coded as homozygous, as PLINK does.
// Called alleles are added to n0/n1, used to polarize the site.
static int parse_gt(const char *f, long *n0, long *n1) {
    // Fast path for the usual "a/b" or "a|b" with single-digit alleles 0 or 1
    if ((f[0] == '0' || f[0] == '1') && (f[1] == '/' || f[1] == '|') && (f[2] == '0' || f[2] == '1')
        && (f[3] == '\0' || f[3] == ':')) {
        int a = f[0] - '0', b = f[2] - '0';
        *n0 += !a + !b;
        *n1 += a + b;
        return a + b;
    }
    char *end;
    long a = strtol(f, &end, 10);
    if (end == f || a > 1) return -1;
    if (*end != '/' && *end != '|') {
        if (a) (*n1)++; else (*n0)++;
        return 2 * (int)a;
    }
    const char *q = end + 1;
    long b = strtol(q, &end, 10);
    if (end == q || b > 1) return -1;
    *n0 += (a == 0) + (b == 0);
    *n1 += a + b;
    return (int)(a + b);
}

// Counts of one parsing thread: per-sample genotype classes and per-criterion record counts
typedef struct {
    int n_samples, n_cols, pass_only;
    char **cols;
    signed char *gt;
    SampleCounts *C;
    long n_records, not_chrx, par, not_snp, not_pass, n_used;
    char *start, *end;            // lines to parse (each ending in '\n'), in parallel mode
} Parser;

static void parser_init(Parser *P, int n_samples, int pass_only) {
    memset(P, 0, sizeof *P);
    P->n_samples = n_samples;
    P->n_cols = n_samples + 9;
    P->pass_only = pass_only;
    P->cols = malloc(P->n_cols * sizeof(char*));
    P->gt = malloc(n_samples);
    P->C = calloc(n_samples, sizeof(SampleCounts));
    if (!P->cols || !P->gt || !P->C) die("OOM");
}

static void parser_free(Parser *P) {
    free(P->cols);
    free(P->gt);
    free(P->C);
}

// Adds the counts of Q to P
static void parser_merge(Parser *P, const Parser *Q) {
    for (int s=0; s<P->n_samples; ++s) {
        P->C[s].z += Q->C[s].z; P->C[s].o += Q->C[s].o; P->C[s].t += Q->C[s].t; P->C[s].n += Q->C[s].n;
    }
    P->n_records += Q->n_records; P->not_chrx += Q->not_chrx; P->par += Q->par;
    P->not_snp += Q->not_snp; P->not_pass += Q->not_pass; P->n_used += Q->n_used;
}

// One VCF record: each one is counted in the first criterion that excludes it
static void parse_record(Parser *P, char *line) {
    if (line[0] == '#' || line[0] == '\0') return;
    char **cols = P->cols;
    int n_cols = P->n_cols;
    if (split_tab(line, cols, n_cols) != n_cols || strchr(cols[n_cols-1], '\t'))
        die("Malformed VCF: record with a number of columns different from the header");
    P->n_records++;

    const char *chrom = cols[0];
    if (strcmp(chrom, "X") && strcmp(chrom, "chrX") && strcmp(chrom, "23")) { P->not_chrx++; return; }
    long pos = strtol(cols[1], NULL, 10);
    if (pos < NONPAR_START || pos > NONPAR_END) { P->par++; return; }
    if (!is_base(cols[3]) || !is_base(cols[4])) { P->not_snp++; return; }
    if (strcmp(cols[6], "PASS") && strcmp(cols[6], ".")) {
        P->not_pass++;
        if (P->pass_only) return;
    }

    long n0 = 0, n1 = 0;
    for (int s=0; s<P->n_samples; ++s) P->gt[s] = parse_gt(cols[9+s], &n0, &n1);
    int flip = P->n_samples > 1 && n1 > n0;
    for (int s=0; s<P->n_samples; ++s) {
        int c = P->gt[s];
        if (c < 0) { P->C[s].n += 1.0; continue; }
        if (flip) c = 2 - c;
        if (c == 0) P->C[s].z += 1.0; else if (c == 1) P->C[s].o += 1.0; else P->C[s].t += 1.0;
    }
    P->n_used++;
}

static void *parse_worker(void *arg) {
    Parser *P = arg;
    for (char *s = P->start; s < P->end; ) {
        char *nl = memchr(s, '\n', (size_t)(P->end - s));
        *nl = '\0';
        if (nl > s && nl[-1] == '\r') nl[-1] = '\0';
        parse_record(P, s);
        s = nl + 1;
    }
    return NULL;
}

// Parses the rest of the file with one Parser per thread: each batch of decompressed bytes is split
// at line boundaries into one part per thread; a line cut at the end of a batch goes to the next one.
static void parse_parallel(Reader *r, Parser *P, int threads) {
    size_t cap = r->cap + (1 << 20), len = r->len - r->pos;
    char *chunk = malloc(cap);
    if (!chunk) die("OOM");
    memcpy(chunk, r->data + r->pos, len);
    int more = 1;
    while (more || len > 0) {
        if (more && (more = refill(r))) {
            while (len + r->len + 1 > cap) {
                cap *= 2;
                if (!(chunk = realloc(chunk, cap))) die("OOM");
            }
            memcpy(chunk + len, r->data, r->len);
            len += r->len;
        }
        if (!more && len > 0 && chunk[len-1] != '\n') chunk[len++] = '\n';  // last line without newline
        char *last = memrchr(chunk, '\n', len);
        if (!last) continue;                 // no complete line yet: read more
        char *s = chunk, *end = last + 1;
        size_t body = (size_t)(end - chunk);
        pthread_t tid[threads];
        for (int i = 0; i < threads; i++) {
            char *e = (i == threads - 1) ? end : chunk + body * (i + 1) / threads;
            if (e < s) e = s;
            if (e < end) e = (char *)memchr(e, '\n', (size_t)(end - e)) + 1;
            P[i].start = s;
            P[i].end = e;
            if (pthread_create(&tid[i], NULL, parse_worker, &P[i])) die("Cannot create thread");
            s = e;
        }
        for (int i = 0; i < threads; i++) pthread_join(tid[i], NULL);
        memmove(chunk, end, len - body);
        len -= body;
    }
    free(chunk);
}

static void write_csv(const char *path, const char *mode, char **samples, int n_samples, SampleCounts *C, int normalize) {
    FILE *f = fopen(path, "w");
    if (!f) die("Cannot open data file for write");

    // Header: sample + columns according to 'mode' (z,o,t,n)
    fprintf(f, "sample");
    for (int i=0; mode[i]; ++i) fprintf(f, ",%c", mode[i]);
    fputc('\n', f);

    for (int s=0; s<n_samples; ++s) {
        double z = C[s].z, o = C[s].o, t = C[s].t, n = C[s].n;

        // Normalize if requested, over the exported columns
        if (normalize) {
            double denom = 0.0;
            for (int i=0; mode[i]; ++i) {
                char m = mode[i];
                if (m=='z') denom += z;
                else if (m=='o') denom += o;
                else if (m=='t') denom += t;
                else if (m=='n') denom += n;
            }
            if (denom > 0.0) {
                z /= denom;
                o /= denom;
                t /= denom;
                n /= denom;
            }
        }

        fprintf(f, "%s", samples[s][0] ? samples[s] : "UNKNOWN_SAMPLE");
        for (int i=0; mode[i]; ++i) {
            char m = mode[i];
            double v = 0.0;
            if (m=='z') v = z; else if (m=='o') v = o; else if (m=='t') v = t; else if (m=='n') v = n;
            fprintf(f, ",%.6f", v);
        }
        fputc('\n', f);
    }
    fclose(f);
}

int main(int argc, char **argv) {
    int pass_only = 0, threads = 1, opt;
    while ((opt = getopt(argc, argv, "pt:")) != -1) {
        if (opt == 'p') pass_only = 1;
        else if (opt == 't') threads = atoi(optarg) > 0 ? atoi(optarg) : 1;
        else return 1;
    }
    if (argc - optind != 5) {
        fprintf(stderr, "Usage: %s [-p] [-t threads] <mode[zotn]> <normalize{0|1}> <out.csv> <stats.json> <vcf[.gz]>\n", argv[0]);
        return 1;
    }
    const char *mode = argv[optind];
    int normalize = (argv[optind+1][0]=='1');
    const char *out_csv = argv[optind+2];
    const char *out_stats = argv[optind+3];

    Reader g;
    reader_open(&g, argv[optind+4], threads);

    size_t cap = 1 << 20;
    char *line = malloc(cap);
    if (!line) die("OOM");

    // Header: samples are the columns after the 9th of the #CHROM line
    int n_samples = 0;
    char **samples = NULL;
    while (read_line(&g, &line, &cap)) {
        if (strncmp(line, "#CHROM", 6) == 0) {
            int n_tabs = 0;
            for (char *p = line; *p; ++p) n_tabs += (*p == '\t');
            char **cols = malloc((n_tabs + 1) * sizeof(char*));
            if (!cols) die("OOM");
            int n = split_tab(line, cols, n_tabs + 1);
            n_samples = (n > 9) ? (n - 9) : 0;
            samples = calloc(n_samples, sizeof(char*));
            for (int i=0; i<n_samples; i++) samples[i] = strdup(cols[9+i]);
            free(cols);
            break;
        }
        if (line[0] != '#') die("Malformed VCF: missing #CHROM header");
    }
    if (n_samples <= 0) die("No samples found");

    // Records, with one Parser per thread
    Parser *P = malloc(threads * sizeof(Parser));
    if (!P) die("OOM");
    for (int i = 0; i < threads; i++) parser_init(&P[i], n_samples, pass_only);
    if (threads == 1) {
        while (read_line(&g, &line, &cap)) parse_record(&P[0], line);
    } else {
        parse_parallel(&g, P, threads);
        for (int i = 1; i < threads; i++) parser_merge(&P[0], &P[i]);
    }
    reader_close(&g);

    write_csv(out_csv, mode, samples, n_samples, P[0].C, normalize);

    FILE *f = fopen(out_stats, "w");
    if (!f) die("Cannot open stats file for write");
    fprintf(f, "{\"num_samples\": %d, \"num_snps_input\": %ld, \"num_records\": %ld, \"not_chrx\": %ld, "
               "\"par\": %ld, \"not_snp\": %ld, \"not_pass\": %ld}\n",
            n_samples, P[0].n_used, P[0].n_records, P[0].not_chrx, P[0].par, P[0].not_snp, P[0].not_pass);
    fclose(f);

    for (int i=0; i<n_samples; i++) free(samples[i]);
    free(samples);
    for (int i = 0; i < threads; i++) parser_free(&P[i]);
    free(P);
    free(line);
    return 0;
}
