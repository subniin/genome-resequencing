// Generates a random ACGT reference in which every k-mer is unique.
// Build: gcc -O2 -std=c11 c/gen_reference.c -o build/c/gen_reference.exe
#include "common.h"

// One bit per k-mer code: has it been used?
static uint64_t *bits;

static int is_used(uint64_t code) {
    return bits[code / 64] >> (code % 64) & 1;
}

static void flip(uint64_t code) {
    bits[code / 64] ^= 1ULL << (code % 64);
}

// Places bases one by one. A base that would repeat a k-mer is rejected; when all four are
// rejected, go back one position and try its next base.
static char *make_reference(size_t N, int k, Rng *rng) {
    if (k < 1 || k > 16 || N > 1ULL << (2 * k)) {
        die("k must be in [1, 16] and N at most 4^k");
    }
    bits = calloc((1ULL << (2 * k)) / 64 + 1, sizeof(uint64_t));
    char *seq = calloc(N + 1, 1);
    uint8_t *first = calloc(N + 1, 1); // random first base of each position
    uint8_t *tried = calloc(N + 1, 1); // how many bases were tried

    size_t i = 0;
    while (i < N) {
        if (tried[i] == 0) {
            first[i] = rng_next(rng) % 4;
        }
        if (tried[i] == 4) { // dead end: undo the previous position
            if (i == 0) {
                die("no unique-kmer sequence found");
            }
            tried[i] = 0;
            i--;
            if (i + 1 >= (size_t)k) {
                flip(kmer_code(seq, i, k));
            }
            continue;
        }
        seq[i] = "ACGT"[(first[i] + tried[i]++) % 4];
        if (i + 1 < (size_t)k) {
            i++;
        } else if (!is_used(kmer_code(seq, i, k))) {
            flip(kmer_code(seq, i, k));
            i++;
        }
    }
    return seq;
}

// Copies `count` random segments of length `len` onto other places that do not overlap them.
static void insert_repeats(char *seq, size_t N, int count, int len, Rng *rng) {
    if (len < 0 || (size_t)len > N / 2) {
        die("repeat length must be at most N/2");
    }
    size_t L = len;
    size_t span = N - L + 1; // valid start positions
    for (int c = 0; c < count; c++) {
        size_t s;
        size_t below; // targets left of the source
        size_t above; // targets right of the source
        do {
            s = rng_next(rng) % span;
            below = s >= L ? s - L + 1 : 0;
            above = s + L < span ? span - (s + L) : 0;
        } while (below + above == 0);
        size_t r = rng_next(rng) % (below + above);
        size_t t = r < below ? r : s + L + (r - below);
        memmove(seq + t, seq + s, L);
    }
}

int main(int argc, char **argv) {
    size_t N = 10000;
    int k = 14;
    int repeats = 0;
    int repeat_len = 0;
    uint64_t seed = 1;
    const char *out_path = "data/ref_10000.txt";
    for (int a = 1; a + 1 < argc; a += 2) {
        const char *flag = argv[a];
        const char *val = argv[a + 1];
        if (!strcmp(flag, "--N")) {
            N = strtoull(val, NULL, 10);
        } else if (!strcmp(flag, "--k")) {
            k = atoi(val);
        } else if (!strcmp(flag, "--seed")) {
            seed = strtoull(val, NULL, 10);
        } else if (!strcmp(flag, "--repeats")) {
            repeats = atoi(val);
        } else if (!strcmp(flag, "--repeat-len")) {
            repeat_len = atoi(val);
        } else if (!strcmp(flag, "--out")) {
            out_path = val;
        } else {
            die("unknown flag %s", flag);
        }
    }

    Rng rng;
    rng_seed(&rng, seed);
    char *seq = make_reference(N, k, &rng);
    insert_repeats(seq, N, repeats, repeat_len, &rng);

    FILE *f = fopen(out_path, "wb");
    if (!f) {
        die("cannot write %s", out_path);
    }
    fprintf(f, "%s\n", seq);
    fclose(f);
    return 0;
}
