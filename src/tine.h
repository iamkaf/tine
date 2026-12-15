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

/* The same render a step at a time, for a program that must keep running
 * meanwhile (a game renders over its ticks). tine_start reads the bank and
 * returns the piece's length in samples, or TINE_EBANK / TINE_EMEM; the job
 * lives at the start of work, and bank, out and work must stay until it is
 * done. Each tine_step does items of work until their cost passes budget (at
 * least one item; a unit of cost is about half a nanosecond of work on a
 * desktop, and no item costs more than about 1,000,000) and returns 0 while
 * there is more, 1 when out holds the piece, or TINE_EBANK / TINE_EMEM. The
 * samples are the same whatever the budgets. One job at a time, as tine_decode. */
int64_t tine_start(const uint8_t *bank, size_t len, int which, int16_t *out, int64_t cap, void *work, size_t wsize);
int tine_step(void *work, int64_t budget);

/* How many samples at the start of out may be played now, while the job goes
 * on: the render streams, so a game can start the piece at once. A looped
 * piece's start takes its tail only at the end, so until then out holds it as
 * on a first play; a tine_step that returns 1 makes it whole (FORMAT.md). */
int64_t tine_ready(const void *work);

/* Memory for a bank's templates, kept from one render to the next (0 for none,
 * the default): a piece then makes only those no piece before it made, and its
 * render starts and runs sooner. It must hold every template of the bank as
 * float (19 MB for a bank of three pieces of a minute or so; FORMAT.md,
 * "Memory"), or it is not used. The room is kept too, in the decoder's own
 * memory, whenever the next piece has the same one. Keep mem while you render.
 * A call forgets what was kept, the room too, so the next render does all its
 * work, as a first one does. */
void tine_keep(void *mem, size_t size);

/* How many things (templates, and rooms' responses) have been made to keep
 * so far, and all made after the first n of them forgotten: between a job's
 * steps, tine_kept notes a place, and tine_keep_first goes back to it. Going
 * back ends the job; the next tine_start then does the work it would do had
 * the job stopped at that step. So a program that renders ahead of what it
 * plays can take back the steps past the point where it changed its mind.
 * The place must be one of the latest job's, from its tine_start on. */
uint32_t tine_kept(void);
void tine_keep_first(uint32_t n);

#endif
