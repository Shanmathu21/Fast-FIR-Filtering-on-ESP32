# Manual FFT optimization steps (float, overlap-save)

All steps use the same setup: 128-tap Q15 filter, FFT 256, 127-sample overlap,
129 new samples per block, 1043-sample 1500 Hz input (`input_q15_1500Hz.txt`).
The files here are PC versions (`main()`, build with gcc).

| Step | File | Transform | ESP32-WROOM-32 time |
|---|---|---|---|
| 1 | [1_direct_dft.c](1_direct_dft.c) | Direct DFT/IDFT, O(N²), `cos`/`sin` per term | 42,760,778 µs (42.76 s) |
| 2 | [2_radix2_one_stage.c](2_radix2_one_stage.c) | One radix-2 split: two 128-point DFTs + twiddles | 17,068,206 µs (17.06 s) |
| 3 | [3_radix2_full_cosf.c](3_radix2_full_cosf.c) (reconstructed) | Full radix-2 FFT, `cosf`/`sinf` inside the butterfly | 134,630 µs |
| 4 | [../pc_reference/esp32_overlap_save.c](../pc_reference/esp32_overlap_save.c) | Full radix-2 FFT, precomputed twiddle table | 13,852 µs |
| 5 | `main/hello_world_main.c` of the ESP-IDF project (not included) | + bit-reverse table, IRAM, flash 80 MHz, CPU 240 MHz | 6,794 µs |

Step 2 is about 2.5× faster than step 1 rather than the ideal 2×. Each half-size DFT
costs a quarter as much (128² vs 256² terms), but the code still evaluates
`cos`/`sin` for every term, and that dominates.

## PC verification (1500 Hz input, 1043 samples)

| Version | vs MATLAB `output_q15` | vs C direct convolution `output_C` |
|---|---|---|
| Step 1, direct DFT | max 2, avg 0.82 LSB | max 1, avg 0.49 LSB |
| Step 2, radix-2 one stage | max 2, avg 0.84 LSB | max 1, avg 0.49 LSB |
| Step 3, full radix-2 (reconstructed) | max 2, avg 0.82 LSB | max 1, avg 0.49 LSB |
| (reference) C direct convolution | max 3, avg 0.92 LSB | — |

Step 3 was rebuilt because the original file was missing. Its forward FFT is PDF Listing 4 as printed
(`pow(2, i+1)`, `cosf`/`sinf` per butterfly). Its IFFT is the `pc_reference/esp32_overlap_save.c` IFFT with the table lookup replaced
by `cosf`/`sinf`, so both transforms behave like the original step.

Steps 1 and 2 are both numerically correct. Steps 1 and 2 differ from each other by at most 1 LSB.
The step-2 file is saved as given, so its sample `printf` is commented out
and it prints only the timing.
