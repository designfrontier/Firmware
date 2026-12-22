# Planner build: serial protocol additions

This build, 51.32, is holey 51.292 with a look-ahead motion planner, numbered and checksummed lines,
acceleration settings, velocity feed-forward, the executing line and peak following error in status reports, a feed hold, at 115200 baud. Everything not listed here is
unchanged from 51.292 (see WebControl's `spec/firmware.md`). A host that sends no numbered lines
and no `M110` sees 51.292 behaviour, except that `ok` means "queued" (below) and the baud.

## Baud

The firmware talks at **115200 baud**, 8N1. Every earlier build (stock 1.26, holey 51.27 to 51.292, and the planner
builds that report 51.29) talks at 57600; 51.30 talks at 115200 too.

- **Rate:** the ATmega2560 runs at 16 MHz with U2X, so UBRR0 is 16 and the real rate is 117647 baud. The Mega's
  16U2 USB bridge divides the same way, so the two ends match exactly; a CH340 bridge is 2.1% off, the same error the
  bootloader works with.
- **Flashing:** the bootloader keeps its own 115200 (`avrdude -cwiring -b115200`), whatever the firmware uses.
- **Detecting the rate:** opening the port drops DTR, which resets the Mega; it prints its boot banner within about
  2 s, and then a status report every 200 ms. A host opens at the rate that last worked. If nothing it recognises
  (the banner, an `ok`, a status report) arrives within 3 s, it reopens the port at the other rate, which resets the
  board again. A host at the wrong rate reads only garbage, and the firmware ignores what it sends.
- **Why 115200:** at 57600 a 32-byte numbered line takes 5.6 ms on the wire. The rate is the one every Mega already
  uses for its bootloader. 250000 also divides exactly, but it needs a custom-rate call on the host (`BOTHER` on
  Linux, `IOSSIOSPEED` on macOS), and the main loop's parsing, not the wire, limits the line rate at 115200.

## Line rate

The main loop parses a numbered `G1` line in about 1.5 ms of CPU (51.30 before this took 4.3 ms), and gets about half
the CPU (the 10 ms planner and PID tick takes the rest). At 115200 baud it takes in up to about 230 lines a second
(about 105 before), so 0.15 mm segments at 800 mm/min (about 90 lines a second) keep the queue full.

## Detecting the build

`B05` replies with three lines:

```
Firmware Version 51.31
Capabilities: planner line-numbers accel-settings status-line feed-forward peak-error feed-hold
ok
```

The version line reads 51.31 (51.30 reads 51.30, 51.292 reads 51.29). Nothing in the firmware depends on the version: it is printed
only here, and the settings version stays 7 (Settings below). Use the capabilities, not the version, to detect
features. The capabilities line is new, and its words are separated by spaces:

| Word | Meaning |
|---|---|
| `planner` | moves are queued, and `ok` means queued (below) |
| `line-numbers` | `N<n> ... *<sum>` lines, `ok N<n>`, `rs N<n>`, `M110` |
| `accel-settings` | `$47` and `$48` |
| `status-line` | `[PE:]` carries the executing line and the queue length |
| `feed-forward` | `$49` |
| `peak-error` | `[PE:]` carries each chain's peak error since the last report |
| `feed-hold` | byte 0x0B holds the queued moves until `~` (Feed hold below); new in 51.31 |

`B05`, like every `B` line, waits for the planner queue to drain before it runs.

## Planner and `ok`

- **Queued moves:** `G0`, `G1`, `G2` and `G3` go into a queue of up to 15 moves, and their `ok` is sent once they are queued. An arc's `ok` comes once its last chord is queued.
- **Full queue:** a move line blocks until a slot frees.
- **Drain points:** these lines wait for every queued move to finish before they run:
  - `G4`, `G10` and `G38`
  - every `M`, `S`, `B` and `$` line
  - a `Z` change that needs the manual-Z prompt

  To learn when motion has ended, send `G4 P0` and wait for its `ok`.
- **Stops:** `!`, `ALARM:` (sled not keeping up), a failed probe and a buffer overflow each empty the queue and the serial ring at once. Queued moves that had already been acknowledged never run.

## Feed hold

Byte **0x0B** (vertical tab) is a realtime command like `!` and `~`: the firmware acts on it wherever it arrives in
the stream, even in the middle of a line, and it never reaches the serial ring. It gets no reply; a `\n` right after
it is ignored.

- **Hold:** the planner slows along its path at `$47` until it stops, mid-move if need be (from 800 mm/min at
  `$47=200`, about 0.4 mm and 0.07 s, plus up to one 10 ms tick before the byte is read). The queue, the serial ring,
  the line numbers and the setpoint stay as they are, Z included. Once stopped, the axes hold position for `$9` ms
  and then let go, as they do when idle (51.31 held them for as long as the hold lasted, so the motors whined).
- **While held:** the status report reads `<Pause,...>`. Lines keep arriving and queuing as usual, and `ok` still
  means queued; a drain point (a `G4`, `M`, `$` or `B` line) waits until the moves before it have run. Since the
  executing line does not change, no `ok` may come for a second or more, so a host must not take that for a lost
  line.
- **Resume:** `~` (which replies `ok`, as before) accelerates from rest back to the planned speeds and carries on
  from the point where the hold stopped, taking hold of any axes that let go on its first step. No line is lost or
  run twice.
- **Stop:** `!`, an alarm or any other stop during a hold or while slowing stops at once and empties the queue, as
  without a hold, and ends the hold.
- **Idle:** a hold with nothing queued holds whatever is queued next until `~`.
- **Older builds:** 0x0B is not special there: it goes into the ring, and when it comes between two lines it is
  trimmed off the next one as whitespace. Hosts send it only to a build that lists `feed-hold`.

## Numbered lines

```
N<n> <line>*<sum>
```

- **`n`:** a decimal line number.
- **`<line>`:** the gcode, B, `$` or M text exactly as for 51.292.
- **`<sum>`:** the XOR of every byte before the `*`, written in decimal (0–255). The XOR includes the `N`, the number and the space.
- **Text rules:** send the line in upper case, with no leading or trailing whitespace and no comments. The firmware trims and upper-cases the line before it checks the sum.
- **Echo:** the firmware echoes `<line>` without the `N` and the sum.

The firmware keeps an expected number `E`, which is 1 at boot. For each numbered line:

| Case | Firmware |
|---|---|
| sum good, `n == E` | runs or queues the line as usual, `E = n + 1`, replies `ok N<n>` (`error: ...` instead if the line fails, as today, and the error counts as the line's ack) |
| sum good, `n < E` | duplicate: replies `ok N<n>` and does not run it again (no echo) |
| sum good, `n > E` | a line was lost: discards it, empties its serial ring and replies `rs N<E>` |
| bad sum, no digits after `*`, or no number after `N` | discards it, empties its serial ring and replies `rs N<E>` |
| un-numbered line in numbered mode (anything but `M110`) | handled as a bad sum |

**One `rs` per gap.** After an `rs`, the firmware discards further numbered lines silently until `N<E>` arrives. There is one exception: a line whose number is at or below the last discarded number means the host has started a new resend pass and its copy of `N<E>` was lost too. That line gets another `rs N<E>`, and the ring is emptied again. Lines with a bad sum never trigger a second `rs`.

**Numbered mode** starts with `M110` or with the first good numbered line, and lasts until boot or a soft reset. In numbered mode every line must be numbered except `M110`.

### `M110 N<n>`

Send it un-numbered and without a sum. It sets `E = n` (`E = 1` if there is no `N`), turns numbered mode on, clears any pending resend and replies with a plain `ok`. It does not wait for the queue. Send `M110 N<first>` before the first numbered line of a job, and again after any stop.

### What resets the counter

| Event | `E` | Numbered mode | Queue and serial ring |
|---|---|---|---|
| Boot or power-on | 1 | off | empty |
| Soft reset (0x18 or backtick) | 1 | off | emptied |
| `!` | unchanged | unchanged | emptied; the line being run gets no `ok` |
| `ALARM:`, failed probe, buffer overflow | unchanged | unchanged | emptied; no `ok` for the lines held |
| `~` | unchanged | unchanged | unchanged |
| 0x0B (feed hold) | unchanged | unchanged | unchanged |
| `M110 N<n>` | `n` | on | unchanged |

After any stop, `E` counts the lines taken from the ring, including the one that was interrupted. Don't rely on its value: send `M110 N<n>` for the line you resume from.

### Host algorithm (the one the simavr tests use)

- **Window:** keep a FIFO of sent copies, each with its byte count (including `\n`) and its number. Send while the bytes in the FIFO plus the next line fit in 127.
- **`ok N<n>`:** pop the FIFO up to and including the first copy numbered `n`. Copies ahead of it were consumed (the ring is FIFO). An `ok N<n>` with no matching copy is a late duplicate; ignore it.
- **`rs N<e>`:** every copy sent so far is either lost or will be discarded. Mark them stale, but keep counting their bytes until the next `ok N` arrives, which frees the stale copies too. Rewind to line `e`. Until that `ok`, keep at most one line (the resend of `e`) in flight.
- **Timeout:** this covers the case where nothing follows a lost line, or the resend of `e` is lost. If no `ok N` or `rs` has come for a second, and a status report since then shows `space` 127 and fewer than 15 queued blocks, everything in flight was consumed or lost. Drop the FIFO and resend from the line after the last `ok N`; any duplicates are acknowledged without running.
- **Lost `ok`:** harmless, because the next `ok N` covers it. A resend of an already-run line only gets `ok N<n>`.
- **`error: ...`:** it acknowledges the oldest copy that has not been discarded, as today.

## Status report

```
<Idle,MPos:x,y,z,WPos:0.000,0.000,0.000>
[PE:lErr,rErr,space,lChain,rChain,line,queued,lAhead,lBehind,rAhead,rBehind]
```

Six fields are added at the end of `[PE:]`. Parsers that read the first five fields are not affected (WebControl's `parse_position_error` reads fields 0–4).

- **`line`:** the `N` of the line whose move is running now (the oldest queued block). With nothing queued, it is the `N` of the line being run, such as a dwell, an M line or a pause. It is 0 when idle or when the line was un-numbered. Every chord of an arc carries its arc's line number.
- **`queued`:** the number of moves in the queue, including the running one (0–15).
- **`lAhead`, `lBehind`, `rAhead`, `rBehind`:** the largest following error of the left and right chain since the last report, each way, in mm with 2 decimals, both 0 or more. Every 10 ms tick takes the error, encoder − setpoint (as `lErr`/`rErr`), signed along the direction the setpoint last moved: positive is ahead, the chain past its setpoint (overshoot), negative is behind (lag). When the setpoint reverses, the old direction holds until the encoder reaches the setpoint, so lag never reads as ahead. Before the setpoint has first moved, the direction is lengthening. The four are copied and zeroed with interrupts off when the report is printed, so each tick counts in exactly one report. An overshoot where the setpoint turns back without stopping reads as behind.

**Resuming after a stop.** The lines before `line` in the last report had finished. `line` itself was running, so resume from it (send `M110 N<line>`, then resend from `line`). Reports come every 200 ms or more, so `line` can be up to one report old.

## Settings

| Key | Meaning | Default | Valid |
|---|---|---|---|
| `$47` | acceleration along the path, mm/s² | 50 | > 0 |
| `$48` | junction deviation (grbl's cornering tolerance), mm | 0.01 | > 0 |
| `$49` | feed-forward gain on the left and right chains | 0 (off) | 0 to 1.5 |

- **Invalid values:** a `$47` or `$48` ≤ 0, or a `$49` outside 0 to 1.5, replies `error: Invalid statement` and is not stored.
- **When they apply:** a `$` line drains the queue first, so a new value applies from the next move.
- **`$$`:** the keys are listed after `$46`.
- **EEPROM:** the values are stored after 51.292's settings block. The settings version stays 7, so flashing this build over 51.292 keeps every setting, and `$47`/`$48`/`$49` start at their defaults. On load, an `$47` outside (0, 1000], a `$48` outside (0, 10] or a `$49` outside [0, 1.5] is reset to its default. Flashing 51.292 back also keeps every setting.
- **Feed-forward:** on each 10 ms tick of a planned move, the left and right chain setpoints' change since the last tick, as motor RPM, times `$49` is added to the position PID's RPM request, and the total stays within ±20 RPM. It is zero on the first tick of a move from rest and whenever a chain length is set or the axes stop (`!`, an alarm, a B-code that sets chain lengths). Z, and chain moves the planner does not run (`B02`, `B09`, `B15`), get none. At `$49=0` the motor commands are those of the build without it. The gain to try is the one that brings the mean following error at speed nearest zero without overshooting at stops: start at 0.5.
- **Unused elsewhere:** none of these keys exist in stock 1.26 (e1e0d02), holey 51.27 (950fb23) or 51.292 (0064955); they reply `error: Invalid statement` there.
