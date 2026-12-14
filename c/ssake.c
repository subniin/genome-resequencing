// SSAKE-style seed-and-extend assembler: sorted k-mer indexes over the reads,
// extension to the right, then to the left.
// Build: gcc -O2 -std=c11 c/ssake.c -o build/c/ssake.exe
#include "common.h"

// Index entry: the first or last kk bases of a read (as a number) and the read id.
typedef struct {
    uint64_t key;
    int id;
} Entry;

static uint64_t *packed; // reads at 2 bits per base, `words` numbers per read
static int words;
static char *read_buf;   // one unpacked read
static char *used;
static int n;       // number of reads
static int L;       // read length
static int o = 15;  // minimum overlap
static int D = 2;   // allowed mismatches
static int kk;      // indexed bases: min(o, 32)

// Restores read `id` to letters. The result is overwritten by the next call.
static const char *unpack(int id) {
    for (int i = 0; i < L; i++) {
        read_buf[i] = "ACGT"[(packed[(size_t)id * words + i / 32] >> (i % 32 * 2)) & 3];
    }
    return read_buf;
}

// Sort by key, then by read id.
static int entry_cmp(const void *pa, const void *pb) {
    const Entry *a = pa;
    const Entry *b = pb;
    if (a->key != b->key) {
        return a->key < b->key ? -1 : 1;
    }
    return a->id - b->id;
}

// Sorted index of the kk bases that begin at `start` in every read.
static Entry *build_index(int start) {
    Entry *index = xrealloc(NULL, n * sizeof(Entry));
    for (int i = 0; i < n; i++) {
        index[i].key = kmer_code(unpack(i), start + kk - 1, kk);
        index[i].id = i;
    }
    qsort(index, n, sizeof(Entry), entry_cmp);
    return index;
}

// First unused read that overlaps the right end (side 0) or left end (side 1) of the contig,
// longest overlap first. Returns its id and sets *ov, or returns -1.
static int find_read(const Entry *index, const Str *contig, int side, int *ov) {
    for (int k = L - 1; k >= o; k--) {
        int in_contig = side == 0 ? (int)contig->n - k : 0; // where the overlap begins
        int in_read = side == 0 ? 0 : L - k;
        int key_end = side == 0 ? in_contig + kk - 1 : k - 1;
        uint64_t key = kmer_code(contig->s, key_end, kk);

        // Binary search for the first entry with this key.
        int lo = 0;
        int hi = n;
        while (lo < hi) {
            int mid = (lo + hi) / 2;
            if (index[mid].key < key) {
                lo = mid + 1;
            } else {
                hi = mid;
            }
        }

        for (; lo < n && index[lo].key == key; lo++) {
            int id = index[lo].id;
            if (!used[id] && mismatches_bounded(unpack(id), in_read, contig->s, in_contig, k, D) <= D) {
                *ov = k;
                return id;
            }
        }
    }
    return -1;
}

// Builds contigs from the seeds in input order and writes them as FASTA.
static void assemble(FILE *out) {
    Entry *prefix = build_index(0);
    Entry *suffix = build_index(L - kk);
    used = calloc(n, 1);
    int count = 0;

    for (int seed = 0; seed < n; seed++) {
        if (used[seed]) {
            continue;
        }
        used[seed] = 1;
        Str contig = {0};
        str_append(&contig, unpack(seed), L);

        int id;
        int ov;
        while ((id = find_read(prefix, &contig, 0, &ov)) >= 0) {
            used[id] = 1;
            str_append(&contig, unpack(id) + ov, L - ov);
        }
        while ((id = find_read(suffix, &contig, 1, &ov)) >= 0) {
            used[id] = 1;
            str_prepend(&contig, unpack(id), L - ov);
        }

        fprintf(out, ">contig_%d\n%s\n", count++, contig.s);
        free(contig.s);
    }
}

// One read per line: upper-cased, ACGT only, all the same length.
// Duplicates are removed and the rest is packed to 2 bits per base.
static void load_reads(const char *path) {
    Lines lines = lines_load(path);
    const char **reads = xrealloc(NULL, lines.n * sizeof(char *));
    for (size_t i = 0; i < lines.n; i++) {
        char *line = lines.v[i];
        int len = strlen(line);
        if (len == 0) {
            continue;
        }
        for (char *c = line; *c; c++) {
            *c = toupper((unsigned char)*c);
            if (!strchr("ACGT", *c)) {
                die("line %zu: non-ACGT base: %c", i + 1, *c);
            }
        }
        if (n == 0) {
            L = len;
        } else if (len != L) {
            die("line %zu: read length %d differs from %d", i + 1, len, L);
        }
        reads[n++] = line;
    }

    if (n > 0) {
        n = dedupe_strings(reads, n);
        words = (L + 31) / 32;
        read_buf = xrealloc(NULL, L + 1);
        read_buf[L] = 0;
        packed = calloc((size_t)n * words, sizeof(uint64_t));
        for (int id = 0; id < n; id++) {
            for (int i = 0; i < L; i++) {
                packed[(size_t)id * words + i / 32] |= (uint64_t)base_index(reads[id][i]) << (i % 32 * 2);
            }
        }
    }
    free(reads);
    free(lines.v);
    free(lines.buf);
}

int main(int argc, char **argv) {
    const char *reads_path = NULL;
    const char *out_path = NULL;
    for (int a = 1; a + 1 < argc; a += 2) {
        if (!strcmp(argv[a], "--reads")) {
            reads_path = argv[a + 1];
        } else if (!strcmp(argv[a], "--o")) {
            o = atoi(argv[a + 1]);
        } else if (!strcmp(argv[a], "--D")) {
            D = atoi(argv[a + 1]);
        } else if (!strcmp(argv[a], "--out")) {
            out_path = argv[a + 1];
        } else {
            die("unknown flag %s", argv[a]);
        }
    }
    if (!reads_path || !out_path) {
        die("usage: ssake --reads FILE --o O --D D --out FASTA");
    }

    load_reads(reads_path);
    if (o < 1 || (n > 0 && o >= L)) {
        die("min overlap must be >= 1 and shorter than the reads");
    }

    FILE *out = fopen(out_path, "wb");
    if (!out) {
        die("cannot write %s", out_path);
    }
    if (n > 0) {
        kk = o < 32 ? o : 32;
        assemble(out);
    }
    fclose(out);
    return 0;
}
