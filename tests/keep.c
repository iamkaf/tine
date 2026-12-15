/* keep BANK BANK: tine_kept and tine_keep_first. A piece is rendered, a second
 * one is left after some steps, and a third is rendered: its steps and its
 * samples must be the same whether the second stopped there, or went on and
 * was taken back. The first is the first bank's
 * first; the others any of the banks' two pieces each, left at several places. */
#include "../src/tine.c"
#include <stdio.h>
#include <stdlib.h>

enum { WORK = 64 << 20, KEEP = 4 << 20, CAP = 100000, BUDGET = 400000 };
static uint8_t bank[2][1 << 16]; static size_t len[2];
static int16_t out[CAP]; static void *work, *keep;

static int64_t begin(int p) { return tine_start(bank[p / 2], len[p / 2], p % 2, out, CAP, work, WORK); }
static uint64_t mix(uint64_t h, uint64_t v) { return (h ^ v) * 0x100000001b3ull; }

/* the third piece's steps, each one's end, and its samples, as one number;
 * *n: the second's steps, when it is not left */
static uint64_t run(size_t size, const int *p, int leave, int past, int *n)
{
    int r; int64_t frames; uint64_t h = 0xcbf29ce484222325ull; uint32_t note;
    tine_keep(keep, size);
    begin(p[0]); while (!tine_step(work, BUDGET)) {}
    begin(p[1]); note = tine_kept();
    for (*n = 0; *n != leave; ) { r = tine_step(work, BUDGET); ++*n; note = tine_kept(); if (r) break; }
    for (int i = 0; i < past && !tine_step(work, BUDGET); i++) {}
    if (past) tine_keep_first(note);
    frames = begin(p[2]);
    do { r = tine_step(work, BUDGET); h = mix(mix(h, (uint64_t)r), (uint64_t)tine_ready(work)); } while (!r);
    if (r < 0) { printf("piece %d is refused: %d\n", p[2], r); exit(1); }
    for (int64_t i = 0; i < frames; i++) h = mix(h, (uint16_t)out[i]);
    return h;
}

int main(int argc, char **argv)
{
    int places = 0, told = 0;
    if (argc != 3) return 2;
    for (int i = 0; i < 2; i++) {
        FILE *f = fopen(argv[i + 1], "rb"); if (!f) return 2;
        len[i] = fread(bank[i], 1, sizeof bank[i], f); fclose(f);
    }
    work = malloc(WORK); keep = malloc(KEEP);
    if (!work || !keep) return 2;
    for (int o = 0; o < 32; o++) {
        int p[3] = {0, o & 3, o >> 2 & 3}, steps, n;
        size_t size = o >> 4 ? KEEP : 0;          /* the room kept alone, then the templates too */
        run(size, p, -1, 0, &steps);
        for (int at = 0; at <= steps; at += 1 + steps / 4, places++) {
            uint64_t stopped = run(size, p, at, 0, &n);
            told |= stopped != run(size, p, -1, 0, &n);   /* where it is left makes a difference to some */
            for (int past = 1; past <= steps; past += steps / 2 + 1)
                if (run(size, p, at, past, &n) != stopped) {
                    printf("pieces %d, %d, %d: %d steps past %d of %d taken back, and the third's steps differ\n", p[0], p[1], p[2], past, at, steps);
                    return 1;
                }
        }
    }
    if (!told) { printf("no place to leave a piece makes a difference\n"); return 1; }
    printf("ok  steps taken back leave no trace, at %d places\n", places);
    return 0;
}
