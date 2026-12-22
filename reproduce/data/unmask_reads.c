/* Heterozygous calls that gnomAD removed from XY samples, estimated from the allelic depths kept in the VCF.
 * gnomAD writes non-PAR X genotypes of samples inferred XY as haploid and sets their heterozygous calls to missing.
 * For biallelic non-PAR SNPs with 0.1 <= AF <= 0.9 it counts, per sample and after polarizing to the major allele:
 *   hom_ref, het, hom_alt (from GT, haploid = homozygous), miss, and miss_het = missing genotypes whose reads support
 *   both alleles (depth >= 10, minor read fraction >= 0.2, the gnomAD allele-balance criterion for a het call).
 * miss_loose repeats the count with a loose criterion (at least 2 reads of each allele, minor fraction >= 0.2).
 * het_strict and het_loose: called hets that meet each criterion, to measure how many hets the criteria detect.
 * Two rows per sample: all records and FILTER = PASS only.
 * Usage: bgzip -dc gnomad...chrX.vcf.bgz | unmask_reads > out.tsv */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define NC 8
int main(void) {
    char *line = NULL; size_t cap = 0; ssize_t len; int n = 0; char **ids = NULL; long *c = NULL; long sites[2] = {0, 0};
    while ((len = getline(&line, &cap, stdin)) > 0) {
        if (line[0] == '#') {
            if (line[1] == '#') continue;
            char *hdr = strdup(line); hdr[strcspn(hdr, "\n")] = 0; int f = 0;
            for (char *t = strtok(hdr, "\t"); t; t = strtok(NULL, "\t"), f++)
                if (f >= 9) { ids = realloc(ids, (n + 1) * sizeof *ids); ids[n++] = t; }
            c = calloc((size_t)n * 2 * NC, sizeof *c); continue;
        }
        char *fld[10]; char *p = line; int k = 0;
        for (fld[k++] = p; k < 10 && (p = strchr(p, '\t')); ) { *p++ = 0; fld[k++] = p; }
        if (k < 10) continue;
        long pos = atol(fld[1]);
        if (pos < 2781480) continue;
        if (pos > 154931043) break;
        if (strlen(fld[3]) != 1 || strlen(fld[4]) != 1) continue;
        char *a = !strncmp(fld[7], "AF=", 3) ? fld[7] : strstr(fld[7], ";AF=");
        if (!a) continue;
        double af = atof(strchr(a, '=') + 1);
        if (af < 0.1 || af > 0.9) continue;
        int ad = -1, i = 0; for (char *t = strtok(fld[8], ":"); t; t = strtok(NULL, ":"), i++) if (!strcmp(t, "AD")) ad = i;
        int pass = !strcmp(fld[6], "PASS"), flip = af > 0.5; sites[0]++; sites[1] += pass;
        p = fld[9];
        for (int s = 0; s < n; s++) {
            int g; /* 0 hom-ref, 1 het, 2 hom-alt, 3 missing; counters 4-5 missing and 6-7 het, strict and loose */
            if (p[0] == '.') g = 3;
            else if (p[1] == '/' || p[1] == '|') g = p[2] == '.' ? 3 : (p[0] - '0') + (p[2] - '0');
            else g = 2 * (p[0] - '0');
            char *e = p; while (*e != '\t' && *e != '\n' && *e) e++;
            long *x = &c[(size_t)s * 2 * NC];
            if ((g == 3 || g == 1) && ad >= 0) {
                char *q = p; int j = 0; while (j < ad && q < e) if (*q++ == ':') j++;
                if (j == ad && q < e && *q != '.') {
                    int r = atoi(q); while (q < e && *q != ',' && *q != ':') q++;
                    if (*q == ',') {
                        int v = atoi(q + 1), m = r < v ? r : v, both = m >= 0.2 * (r + v), k = g == 1 ? 6 : 4;
                        if (both && r + v >= 10) { x[k]++; if (pass) x[NC + k]++; }
                        if (both && m >= 2) { x[k + 1]++; if (pass) x[NC + k + 1]++; }
                    }
                }
            }
            if (flip && g < 3) g = 2 - g;
            c[(size_t)s * 2 * NC + g]++; if (pass) c[(size_t)s * 2 * NC + NC + g]++;
            p = e + 1;
        }
    }
    printf("sample\tfilter\thom_ref\thet\thom_alt\tmiss\tmiss_het\tmiss_loose\thet_strict\thet_loose\n");
    for (int s = 0; s < n; s++) for (int f = 0; f < 2; f++) {
        long *x = c + (size_t)s * 2 * NC + f * NC;
        printf("%s\t%s\t%ld\t%ld\t%ld\t%ld\t%ld\t%ld\t%ld\t%ld\n", ids[s], f ? "PASS" : "all", x[0], x[1], x[2], x[3], x[4], x[5], x[6], x[7]);
    }
    fprintf(stderr, "sites: %ld all, %ld PASS\n", sites[0], sites[1]);
    return 0;
}
