// Evaluates contigs against the reference (SNP calls) and the sample (accuracy).
// Build: gcc -O2 -std=c11 c/evaluate.c -o build/c/evaluate.exe
#include "common.h"

// A reference k-mer and where it starts.
typedef struct {
    uint64_t code;
    size_t pos;
} RefKmer;

// A contig position that matches the reference: diag = reference position - contig position.
typedef struct {
    int cpos;
    int64_t diag;
} Anchor;

static int refk_cmp(const void *pa, const void *pb) {
    const RefKmer *a = pa;
    const RefKmer *b = pb;
    return a->code < b->code ? -1 : a->code > b->code;
}

static int longest_first(const void *pa, const void *pb) {
    size_t a = *(const size_t *)pa;
    size_t b = *(const size_t *)pb;
    return a > b ? -1 : a < b;
}

// Start position of `code` in the reference, or -1 if it is absent or occurs more than once.
static int64_t find_unique(const RefKmer *index, size_t n, uint64_t code) {
    size_t lo = 0;
    size_t hi = n;
    while (lo < hi) {
        size_t mid = (lo + hi) / 2;
        if (index[mid].code < code) {
            lo = mid + 1;
        } else {
            hi = mid;
        }
    }
    if (lo == n || index[lo].code != code || (lo + 1 < n && index[lo + 1].code == code)) {
        return -1;
    }
    return index[lo].pos;
}

int main(int argc, char **argv) {
    const char *contigs_path = NULL;
    const char *ref_path = NULL;
    const char *sample_path = NULL;
    const char *truth_path = NULL;
    int k = 24;
    for (int a = 1; a + 1 < argc; a += 2) {
        const char *flag = argv[a];
        const char *val = argv[a + 1];
        if (!strcmp(flag, "--contigs")) {
            contigs_path = val;
        } else if (!strcmp(flag, "--ref")) {
            ref_path = val;
        } else if (!strcmp(flag, "--sample")) {
            sample_path = val;
        } else if (!strcmp(flag, "--truth")) {
            truth_path = val;
        } else if (!strcmp(flag, "--k")) {
            k = atoi(val);
        } else {
            die("unknown flag %s", flag);
        }
    }
    if (!contigs_path || !ref_path || !sample_path || !truth_path || k < 1 || k > 32) {
        die("usage: evaluate --contigs F --ref F --sample F --truth TSV [--k 1..32 (default 24)]");
    }
    Str ref = read_fasta_seq(ref_path);
    Str sample = read_fasta_seq(sample_path);
    size_t N = ref.n;

    // Truth SNPs: truth[pos] is the planted base (0 = none).
    char *truth = calloc(N + 1, 1);
    size_t n_truth = 0;
    Lines tl = lines_load(truth_path);
    for (size_t i = 0; i < tl.n; i++) {
        if (tl.v[i][0]) {
            size_t p = strtoull(tl.v[i], NULL, 10);
            if (p < N) {
                truth[p] = strrchr(tl.v[i], '\t')[1];
            }
            n_truth++;
        }
    }

    // Sorted index of all reference k-mers.
    uint64_t mask = k == 32 ? ~0ULL : (1ULL << (2 * k)) - 1;
    RefKmer *index = xrealloc(NULL, N * sizeof(RefKmer));
    size_t nk = 0;
    uint64_t code = 0;
    for (size_t q = 0; q < N; q++) {
        code = ((code << 2) | base_index(ref.s[q])) & mask;
        if (q + 1 >= (size_t)k) {
            index[nk++] = (RefKmer){code, q + 1 - k};
        }
    }
    qsort(index, nk, sizeof(RefKmer), refk_cmp);

    // Contigs: each '>' starts a new one; the lines after it are joined.
    Lines cl = lines_load(contigs_path);
    Str *contigs = calloc(cl.n + 1, sizeof(Str));
    int n_contigs = 0;
    for (size_t i = 0; i < cl.n; i++) {
        if (cl.v[i][0] == '>') {
            n_contigs++;
        } else if (n_contigs) {
            str_append(&contigs[n_contigs - 1], cl.v[i], strlen(cl.v[i]));
        }
    }
    size_t *lens = xrealloc(NULL, n_contigs * sizeof(size_t));
    int misassemblies = 0;
    int unaligned_contigs = 0;
    size_t total = 0, aligned = 0, matched = 0, called = 0, hits = 0, covered = 0;
    char *seen = calloc(N + 1, 1);   // reference position covered by a contig
    char *counted = calloc(N + 1, 1); // SNP call at this position already counted

    for (int ci = 0; ci < n_contigs; ci++) {
        const char *c = contigs[ci].s;
        int len = contigs[ci].n;
        lens[ci] = len;
        total += len;

        // Anchors: k-mers of the contig that occur exactly once in the reference.
        Anchor *anchors = xrealloc(NULL, len * sizeof(Anchor));
        int na = 0;
        uint64_t cc = 0;
        for (int i = 0; i < len; i++) {
            cc = ((cc << 2) | base_index(c[i])) & mask;
            if (i + 1 >= k) {
                int64_t pos = find_unique(index, nk, cc);
                if (pos >= 0) {
                    anchors[na++] = (Anchor){i + 1 - k, pos - (i + 1 - k)};
                }
            }
        }

        // Drop isolated anchors: diagonal differs from both neighbours.
        if (na > 1) {
            int kept = 0;
            int64_t prev = 0;
            for (int i = 0; i < na; i++) {
                int64_t d = anchors[i].diag;
                if ((i > 0 && d == prev) || (i + 1 < na && d == anchors[i + 1].diag)) {
                    anchors[kept++] = anchors[i];
                }
                prev = d;
            }
            na = kept;
        }
        if (na == 0) {
            unaligned_contigs++;
            free(anchors);
            continue;
        }
        aligned += len;

        // Each run of equal diagonals is one segment; compare its bases.
        int from = 0;
        int start = 0;
        for (int a = 1; a <= na; a++) {
            if (a < na && anchors[a].diag == anchors[a - 1].diag) {
                continue;
            }
            if (a < na) {
                misassemblies++;
            }
            int first = start == 0 ? 0 : anchors[start].cpos;
            if (first < from) {
                first = from; // never score a contig base twice
            }
            from = a == na ? len : anchors[a - 1].cpos + k;
            for (int i = first; i < from; i++) {
                int64_t q = i + anchors[start].diag;
                if (q < 0 || q >= (int64_t)N) {
                    continue;
                }
                seen[q] = 1;
                matched += c[i] == sample.s[q];
                if (c[i] != ref.s[q] && !counted[q]) { // a called SNP
                    counted[q] = 1;
                    called++;
                    hits += truth[q] == c[i];
                }
            }
            start = a;
        }
        free(anchors);
    }

    // N50: length at which the longest contigs reach half of all bases.
    qsort(lens, n_contigs, sizeof(size_t), longest_first);
    size_t n50 = 0;
    size_t sum = 0;
    for (int i = 0; i < n_contigs && n50 == 0; i++) {
        sum += lens[i];
        if (sum * 2 >= total) {
            n50 = lens[i];
        }
    }
    for (size_t q = 0; q < N; q++) {
        covered += seen[q];
    }

    printf("accuracy=%.6f\n", aligned ? (double)matched / aligned : 0.0);
    printf("snp_recall=%.6f\n", n_truth ? (double)hits / n_truth : 0.0);
    printf("snp_precision=%.6f\n", called ? (double)hits / called : 0.0);
    printf("n_contigs=%d\n", n_contigs);
    printf("n50=%zu\n", n50);
    printf("covered_frac=%.6f\n", N ? (double)covered / N : 0.0);
    printf("misassemblies=%d\n", misassemblies);
    printf("unaligned_contigs=%d\n", unaligned_contigs);
    printf("unaligned_bases_frac=%.6f\n", total ? (double)(total - aligned) / total : 0.0);
    return 0;
}
