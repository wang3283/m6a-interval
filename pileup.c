/* Count A, C, G and T at every position of one chromosome.
 *
 * usage:  samtools view ... chromosome | ./pileup min_base_quality chromosome_length > counts
 * input:  SAM text sorted by coordinate, one chromosome only
 * output: binary records, uint32 position (1-based) and four uint16 counts (A, C, G, T)
 *
 * Bases below the quality limit are skipped. Where two mates overlap, only the first one is counted.
 */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define TABLE_BITS 23   /* size of the read name table; enough for about 6 million pairs per chromosome */

typedef struct { uint64_t name; uint32_t end; } Mate;   /* hash of the read name, last position of the first mate */

int main(int argc, char **argv) {
    if (argc != 3) { fprintf(stderr, "usage: pileup min_base_quality chromosome_length\n"); return 1; }
    int min_quality = atoi(argv[1]) + 33;
    size_t length = strtoul(argv[2], 0, 10) + 2;
    size_t mask = ((size_t)1 << TABLE_BITS) - 1, used = 0;
    uint16_t *count = calloc(length * 4, sizeof(uint16_t));
    Mate *table = calloc(mask + 1, sizeof(Mate));
    if (!count || !table) { fprintf(stderr, "pileup: not enough memory\n"); return 3; }

    static char buffer[1 << 20];
    setvbuf(stdout, buffer, _IOFBF, sizeof buffer);
    int8_t code[256];
    memset(code, -1, sizeof code);
    code['A'] = 0; code['C'] = 1; code['G'] = 2; code['T'] = 3;

    char *line = NULL;
    size_t capacity = 0;
    while (getline(&line, &capacity, stdin) > 0) {
        /* first 11 columns of the SAM line */
        char *field[11], *p = line;
        int i = 0;
        for (; i < 11; i++) {
            field[i] = p;
            p = strpbrk(p, "\t\n");
            if (!p) break;
            *p++ = 0;
        }
        if (i < 11) continue;

        /* has the other mate been seen already? */
        uint64_t name = 1469598103934665603ULL;
        for (char *c = field[0]; *c; c++) name = (name ^ (uint8_t)*c) * 1099511628211ULL;
        name |= 1;
        size_t slot = name & mask;
        while (table[slot].name && table[slot].name != name) slot = (slot + 1) & mask;
        uint32_t counted_to = table[slot].name ? table[slot].end : 0;

        /* walk along the CIGAR */
        char *cigar = field[5], *base = field[9], *quality = field[10];
        uint32_t position = strtoul(field[3], 0, 10);
        while (*cigar) {
            long n = strtol(cigar, &cigar, 10);
            char op = *cigar++;
            if (op == 'M') {
                for (long j = 0; j < n; j++, position++) {
                    if (position <= counted_to || position >= length || quality[j] < min_quality) continue;
                    int b = code[(uint8_t)base[j]];
                    size_t cell = (size_t)position * 4 + b;
                    if (b >= 0 && count[cell] < 65535) count[cell]++;
                }
                base += n; quality += n;
            } else if (op == 'I' || op == 'S') {
                base += n; quality += n;
            } else if (op == 'D' || op == 'N') {
                position += n;
            }
        }

        if (!table[slot].name) {
            if (used >= (mask >> 2) * 3) { fprintf(stderr, "pileup: too many reads, increase TABLE_BITS\n"); return 2; }
            table[slot].name = name;
            table[slot].end = position - 1;
            used++;
        }
    }

    for (uint32_t r = 0; r < length; r++) {
        uint16_t *x = count + (size_t)r * 4;
        if (x[0] | x[1] | x[2] | x[3]) { fwrite(&r, 4, 1, stdout); fwrite(x, 2, 4, stdout); }
    }
    return 0;
}
