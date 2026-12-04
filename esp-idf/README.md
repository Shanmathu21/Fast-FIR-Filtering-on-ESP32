# ESP-IDF FFT filtering (ESP32-WROOM-32)

## Float FFT with esp-dsp (report: 6,436 µs, max error 1)

[float_fft_espdsp_fc32.c](float_fft_espdsp_fc32.c) is **reconstructed**, because the original file was not available.
It follows the structure of `fixed_point_sc16_v2.c` (same blocks, same conjugate-trick inverse FFT),
but uses esp-dsp's float FFT (`dsps_fft2r_fc32` + `dsps_bit_rev_fc32`), so no scaling is needed.
On the PC (bit-exact copy of the esp-dsp ANSI float FFT) it gives max 2 / avg 0.82 LSB vs MATLAB,
and **max 1** vs C convolution, the same as the report's Figure 4. Measure it on the board before quoting a time.

## Float FFT: hardware and memory optimization steps

All six versions use overlap-save (FFT 256, 127 overlap, 129 new samples per block)
with a hand-written radix-2 FFT. The original ESP-IDF project (`fft_filter`) is not included here.
The tables were emptied in the pasted copies, and `tw_imag` was missing from v3, v4 and v6.
All values were filled from that project's `main/hello_world_main.c`.

| File | What changed |
|---|---|
| [float_fft_v1.c](float_fft_v1.c) | Twiddle and bit-reverse tables built once at start-up, `esp_timer` timing |
| [float_fft_v2.c](float_fft_v2.c) | Same, but calls `bit_reverse()` directly (table unused); forward bit-reversal swaps only the real part; prints samples |
| [float_fft_v3.c](float_fft_v3.c) | Tables are `const` (compile time); real-only swaps and IFFT scaling; truncation instead of `lrintf`; `memcpy` |
| [float_fft_v4.c](float_fft_v4.c) | + FFT/IFFT in IRAM, arrays in DRAM, `tw_step` hoisted out of the inner loop, `b >> 1`, `× 0.00390625f` instead of `/ 256` |
| [float_fft_v5.c](float_fft_v5.c) | + 16-byte alignment, IFFT output `(int32_t)real >> 8`, **no saturation**, timer stops before the output copy |
| [float_fft_v6.c](float_fft_v6.c) | v5 + FreeRTOS: producer task on core 0, consumer on core 1, 1-slot queue |

Report timings for this stage: precomputed twiddles 13,852 µs → bit shifting 10,412 µs → IRAM 10,222 µs
→ flash settings 10,196 µs → 240 MHz CPU **6,794 µs**.

### PC check (1500 Hz input, 1043 samples)

| Version | vs MATLAB | vs C direct convolution |
|---|---|---|
| v1, v2 | max 2, avg 0.82 LSB | max 1, avg 0.49 LSB |
| v3, v4 | max 3, avg 0.53 LSB | max 1, avg 0.49 LSB |
| v5, v6 | **max 65535**, avg 755 LSB | **max 65535** |

### Bug in v5 and v6: overflow wraps instead of saturating
The correctly filtered signal goes slightly past the int16 range in 12 samples
(passband ripple with a full-scale input). The C convolution and v1–v4 clip these samples to ±32767/−32768.
v5 and v6 copy the int32 value straight into `int16_t`, so it wraps to the opposite sign.
For example, at n = 89 the correct output is −32768, but v5 gives +32631. Fix, in the output copy:

```c
int32_t y = output[OVERLAP + i];
if (y >  32767) y =  32767;
if (y < -32768) y = -32768;
outputBlock[i] = (int16_t)y;
```

### Issues in v6 (FreeRTOS)
- **No parallelism.** `dft_task()` and `idft_task()` are both called from the consumer task on core 1,
  one after the other. Core 0 only computes H once. The queue just copies 2 KB in and out for every block,
  so v6 does extra work for the same result.
- **Race at start-up.** Both tasks start at the same time on different cores, with nothing making the
  consumer wait for H. The first block(s) can be filtered with an H that is all zero or half computed.
  (The PC check ran the producer first, so it does not show this.)
- **Timing prints 0.** `totalBlockTimeUs` is never updated, because there are no `esp_timer_get_time()` calls.
- **Stack.** A 4096-byte stack holds a 2 KB `fft_block_t` local plus `printf`, which is close to the limit.

With real threads on the PC, the original v6 filtered the whole first block wrongly in 3 of 5 runs
(136 wrong samples starting at n = 2) because H was not ready yet. The other 2 runs had only the 12 wrapped samples.

### Fixed versions

| File | Fixes | PC check |
|---|---|---|
| [float_fft_v5_fixed.c](float_fft_v5_fixed.c) | Output saturated to int16 (in the output copy, after `tEnd`, so the timed part is unchanged) | vs MATLAB max 3, avg 0.92 · vs C convolution max 1, avg 0.008 |
| [float_fft_v6_fixed.c](float_fft_v6_fixed.c) | Real two-core pipeline, see below | same as v5 fixed, identical in 3 threaded runs |

`float_fft_v6_fixed.c` keeps the producer/consumer design of v6:
- **Core 0, producer:** computes H first, then for every block loads the input, runs the FFT (`dft_task`),
  sends the spectrum to the queue and updates the overlap buffer (core 0 owns `inputBlock`).
- **Core 1, consumer:** receives each block, multiplies by H, runs the IFFT (`idft_task`) and saturates the output.
  While core 1 works on block k, core 0 is already transforming block k+1.
- **No race:** the first block is sent only after H is ready, and the consumer cannot start before receiving it.
- `validSamples` travels inside `fft_block_t`, so the last partial block prints the right number of samples.
- **Timing:** `totalBlockTimeUs` runs from the first FFT start (core 0) to the last IFFT end (core 1).
  This is wall-clock pipeline time, so it is not directly comparable with the per-block sum in v1–v5.
- The 2 KB block buffers are `static`, and the task stacks are 8192 bytes.
- `PRINT_OUTPUT 1` prints the samples. Keep it 0 when measuring, because UART printing slows the consumer.

To run one on the board, copy it over `main/hello_world_main.c` of the ESP-IDF project.

---

# Fixed-point FFT filtering with esp-dsp (ESP-IDF)

Overlap-save (FFT 256, 127 overlap, 129 new samples per block) using the 16-bit complex
FFT `dsps_fft2r_sc16_ae32` from `espressif/esp-dsp`. Entry point is `app_main()`.
The original ESP-IDF project (`fft_filter`) is not included here.

| File | Coefficients | Multiply | Report |
|---|---|---|---|
| [fixed_point_sc16_v1.c](fixed_point_sc16_v1.c) | `B << 2` | int32, `>> 6` (rounded), no saturation | — |
| [fixed_point_sc16_v2.c](fixed_point_sc16_v2.c) | `B << 3` | int64, `>> 7` (rounded), saturate to int16 | 7,880 µs, max error 213 |

Both versions: input `>> 2`, inverse FFT done by conjugate → forward FFT → conjugate,
output `<< 7`.

## Scaling: the gain is correct
The esp-dsp sc16 FFT halves the data at each of its 8 stages (×1/256 per transform).
For v2: (x/4)·(8B) / 256 (forward) / 256 (filter FFT) / 2⁷ (multiply) / 256 (inverse) · 256 · 2⁷
= x·B / 32768, which is unity gain. v1 works out the same way.

## PC check (bit-exact emulation of the esp-dsp ANSI FFT, 1500 Hz input)

| Version | vs MATLAB | vs C direct convolution | SNR |
|---|---|---|---|
| v1 | max 209, avg 49.2 LSB | max 208, avg 49.5 LSB | 51.1 dB |
| v2 | max **213**, avg 46.5 LSB | max 214, avg 46.8 LSB | 51.6 dB |

The v2 max error of 213 LSB is the same figure as the report's Figure 5.
(The ESP32 build uses the `ae32` assembly version of the FFT, while this check used the ANSI version.)

## Why the error is about 200 LSB
1. **Output resolution.** After the inverse FFT the signal sits at y/128 in an int16, and
   the final `<< 7` restores the gain. So every output is a multiple of 128 LSB.
   On the PC, 1028 of 1043 samples were exact multiples of 128, and the other 15 were clipped at 32767.
   Rounding alone gives up to ±64 LSB.
2. **Rounding at every stage.** 8 stages forward + 8 stages inverse, each rounding after the halving,
   on top of the `>> 2` on the input.
3. **There is no room left for more gain.** In the passband, X ≈ 4096 and H ≈ 1024, so the product
   after `>> 7` is already near 32767. That's why v2 needed saturation.
   Increasing H precision (v1 → v2) therefore changed almost nothing.

16 bits are not enough when 16 halving stages run back to back. The installed esp-dsp also has
float FFTs (`dsps_fft2r_fc32_ae32`, `dsps_fft4r_fc32`) that use the ESP32's FPU and keep full precision.
