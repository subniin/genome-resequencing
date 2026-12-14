// Generates a sample genome from a reference (SNPs only) and samples short reads from it.
// Build: gcc -O2 -std=c11 c/gen_reads.c -o build/c/gen_reads.exe
#include <math.h>
#include "common.h"
#ifdef _WIN32
#include <direct.h>
#define MKDIR(p) _mkdir(p)
#else
#include <sys/stat.h>
#define MKDIR(p) mkdir(p, 0777)
#endif

// Uniform integer in [0, range). Same method as C++ uniform_int_distribution, so the data
// stays identical to earlier experiments.
static uint64_t random_below(Rng *r, uint64_t range) {
    unsigned __int128 prod = (unsigned __int128)rng_next(r) * range;
    if ((uint64_t)prod < range) {
        uint64_t threshold = -range % range;
        while ((uint64_t)prod < threshold) {
            prod = (unsigned __int128)rng_next(r) * range;
        }
    }
    return prod >> 64;
}

// Uniform number in [0, 1).
static double random_unit(Rng *r) {
    double v = (double)rng_next(r) / 18446744073709551616.0;
    return v >= 1.0 ? nextafter(1.0, 0.0) : v;
}

// Creates the directory and its parents, then opens dir/name for writing.
static FILE *open_in(const char *dir, const char *name) {
    char path[1024];
    snprintf(path, sizeof path, "%s/%s", dir, name);
    for (char *c = path + 1; *c; c++) {
        if (*c == '/' || *c == '\\') {
            char sep = *c;
            *c = 0;
            MKDIR(path);
            *c = sep;
        }
    }
    FILE *f = fopen(path, "wb");
    if (!f) {
        die("cannot write %s", path);
    }
    return f;
}

int main(int argc, char **argv) {
    const char *ref_path = NULL;
    const char *out_dir = NULL;
    int L = 30;
    int snps = 50;
    double coverage = 10;
    double err = 0;
    uint64_t seed = 1;
    for (int a = 1; a + 1 < argc; a += 2) {
        const char *flag = argv[a];
        const char *val = argv[a + 1];
        if (!strcmp(flag, "--ref")) {
            ref_path = val;
        } else if (!strcmp(flag, "--L")) {
            L = atoi(val);
        } else if (!strcmp(flag, "--coverage")) {
            coverage = atof(val);
        } else if (!strcmp(flag, "--snps")) {
            snps = atoi(val);
        } else if (!strcmp(flag, "--err")) {
            err = atof(val);
        } else if (!strcmp(flag, "--seed")) {
            seed = strtoull(val, NULL, 10);
        } else if (!strcmp(flag, "--out")) {
            out_dir = val;
        } else {
            die("unknown flag %s", flag);
        }
    }
    if (!ref_path || !out_dir) {
        die("usage: gen_reads --ref FILE --L L --coverage C --snps K --err P --seed S --out DIR");
    }

    Str sample = read_fasta_seq(ref_path); // the reference; SNPs turn it into the sample
    size_t n = sample.n;
    if (strspn(sample.s, "ACGT") != n) {
        die("non-ACGT base in reference");
    }
    if (L <= 0 || (size_t)L > n || snps < 0 || (size_t)snps > n || !(err >= 0 && err < 1)) {
        die("need 0 < L <= N, 0 <= snps <= N, 0 <= err < 1");
    }
    Rng rng;
    rng_seed(&rng, seed);

    // SNPs: `snps` different random positions get a different base.
    FILE *truth = open_in(out_dir, "truth_snps.tsv");
    char *chosen = calloc(n, 1);
    for (int count = 0; count < snps;) {
        size_t p = rng_next(&rng) % n;
        if (chosen[p]) {
            continue;
        }
        chosen[p] = 1;
        char ref = sample.s[p];
        do {
            sample.s[p] = "ACGT"[rng_next(&rng) % 4];
        } while (sample.s[p] == ref);
        fprintf(truth, "%zu\t%c\t%c\n", p, ref, sample.s[p]);
        count++;
    }
    fclose(truth);

    FILE *f = open_in(out_dir, "sample.txt");
    fprintf(f, "%s\n", sample.s);
    fclose(f);

    // Reads: N * coverage / L pieces of length L from random starts; each base is wrong
    // with probability err.
    f = open_in(out_dir, "reads.txt");
    size_t m = llround((double)n * coverage / L);
    char *read = calloc(L + 1, 1);
    for (size_t i = 0; i < m; i++) {
        memcpy(read, sample.s + random_below(&rng, n - L + 1), L);
        for (int j = 0; err > 0 && j < L; j++) {
            if (random_unit(&rng) < err) {
                read[j] = "ACGT"[(base_index(read[j]) + 1 + rng_next(&rng) % 3) % 4];
            }
        }
        fprintf(f, "%s\n", read);
    }
    fclose(f);
    return 0;
}
