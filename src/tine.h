/* Music bank decoder (FORMAT.md). Build: cc -O2 -ffp-contract=off -c tine.c
 * (tine.c includes room.c and conv.c from its own directory). */
#ifndef TINE_H
#define TINE_H
#include <stddef.h>
#include <stdint.h>

#define TINE_EBANK (-1)   /* the bank is malformed */
#define TINE_EMEM  (-2)   /* work or out is too small */

/* Renders piece `which` of the bank into out (48 kHz mono, 16-bit) and returns
 * its length in samples, or TINE_EBANK / TINE_EMEM. All memory comes from work
 * (FORMAT.md, "Memory"); the bank is only read. Not reentrant: the room and the
 * convolution keep static buffers. */
int64_t tine_decode(const uint8_t *bank, size_t len, int which, int16_t *out, int64_t cap, void *work, size_t wsize);

#endif
