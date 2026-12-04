# ESP-IDF FFT filtering (ESP32-WROOM-32)

## Float FFT with esp-dsp (report: 6,436 µs, max error 1)

[float_fft_espdsp_fc32.c](float_fft_espdsp_fc32.c) is **reconstructed**, because the original file was not available.
It follows the structure of `fixed_point_sc16_v2.c` (same blocks, same conjugate-trick inverse FFT),
but uses esp-dsp's float FFT (`dsps_fft2r_fc32` + `dsps_bit_rev_fc32`), so no scaling is needed. Measure it on the board before quoting a time.

## Float FFT: hardware and memory optimization steps

All six versions use overlap-save (FFT 256, 127 overlap, 129 new samples per block)
with a hand-written radix-2 FFT. The original ESP-IDF project (`fft_filter`) is not included here.

| File | What changed |
|---|---|
| [float_fft_v1.c](float_fft_v1.c) | Twiddle and bit-reverse tables built once at start-up, `esp_timer` timing |
| [float_fft_v2.c](float_fft_v2.c) | Same, but calls `bit_reverse()` directly (table unused); forward bit-reversal swaps only the real part; prints samples |
| [float_fft_v3.c](float_fft_v3.c) | Tables are `const` (compile time); real-only swaps and IFFT scaling; truncation instead of `lrintf`; `memcpy` |
| [float_fft_v4.c](float_fft_v4.c) | + FFT/IFFT in IRAM, arrays in DRAM, `tw_step` hoisted out of the inner loop, `b >> 1`, `× 0.00390625f` instead of `/ 256` |
| [float_fft_v5.c](float_fft_v5.c) | + 16-byte alignment, IFFT output `(int32_t)real >> 8`, timer stops before the (saturating) output copy |
| [float_fft_v6.c](float_fft_v6.c) | v5 + FreeRTOS: FFT on core 0, multiply + IFFT on core 1, blocks passed through a queue |

Report timings for this stage: precomputed twiddles 13,852 µs → bit shifting 10,412 µs → IRAM 10,222 µs
→ flash settings 10,196 µs → 240 MHz CPU **6,794 µs**.

### Version 5: alignment and integer output
- Tables and FFT arrays aligned to 16 bytes.
- IFFT output scaled with `(int32_t)real >> 8` (bit shift instead of a float divide).
- The timer stops right after the IFFT. The output copy (int32 → int16, saturated to ±32767/−32768) comes after it:

```c
int32_t y = output[OVERLAP + i];
if (y >  32767) y =  32767;
if (y < -32768) y = -32768;
outputBlock[i] = (int16_t)y;
```

### Version 6: FreeRTOS dual-core pipeline
Same FFT/IFFT code as v5, split across both cores with a queue between them:
- **Core 0, producer:** computes H first, then for every block loads the input, runs the FFT (`dft_task`),
  sends the spectrum to the queue and updates the overlap buffer (core 0 owns `inputBlock`).
- **Core 1, consumer:** receives each block, multiplies by H, runs the IFFT (`idft_task`) and saturates the output.
  While core 1 works on block k, core 0 is already transforming block k+1.
- The first block is sent only after H is ready, so the consumer never uses an incomplete H.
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

## Why the error is about 200 LSB (report: max error 213)
1. **Output resolution.** After the inverse FFT the signal sits at y/128 in an int16, and
   the final `<< 7` restores the gain. So every output is a multiple of 128 LSB.
   Rounding alone gives up to ±64 LSB.
2. **Rounding at every stage.** 8 stages forward + 8 stages inverse, each rounding after the halving,
   on top of the `>> 2` on the input.
3. **There is no room left for more gain.** In the passband, X ≈ 4096 and H ≈ 1024, so the product
   after `>> 7` is already near 32767. That's why v2 needed saturation.
   Increasing H precision (v1 → v2) therefore changed almost nothing.

16 bits are not enough when 16 halving stages run back to back. The installed esp-dsp also has
float FFTs (`dsps_fft2r_fc32_ae32`, `dsps_fft4r_fc32`) that use the ESP32's FPU and keep full precision.
