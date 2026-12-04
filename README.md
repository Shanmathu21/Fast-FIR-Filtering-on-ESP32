# Performance Optimization of FIR Filters on ESP32 Using Circular Buffers and FFT

A 128-tap linear-phase FIR low-pass filter for SDR I/Q data, designed in MATLAB and
implemented and optimized on the ESP8266 and ESP32-WROOM-32. Both time-domain (convolution) and
frequency-domain (FFT, overlap-save) methods are covered, from a naive version down to an optimized one.

Full write-ups: [design proposal](docs/filter_design_proposal.pdf) and
[optimization report](docs/FIR_filter_optimization_report.pdf).

## Filter selection

| Parameter | Value |
|---|---|
| Type | Low-pass FIR, linear phase (symmetric coefficients) |
| Passband | 0–3 kHz |
| Sample rate | 52.1 kHz |
| Length | 128 taps (order 127) |
| Design | `fir1(127, 3000/26050, kaiser(128, 6))` |
| Coefficients | Q15, `B = round(b * 32768)` |

Measured from the design ([matlab/filter_visualize.m](matlab/filter_visualize.m)):

| Metric | Value |
|---|---|
| −3 dB / −6 dB frequency | 2824 Hz / 3002 Hz |
| Passband ripple (0–1.5 kHz) | 0.0078 dB |
| Stopband peak (≥ 4 kHz) | −65.4 dB (double), −64.5 dB (Q15) |
| DC gain | 0.99982 (sum of Q15 taps = 32762) |
| Group delay | 63.5 samples = 1.219 ms, constant (linear phase) |

![Filter response](figures/filter_response.png)

### Why a Kaiser window
At the same length (128 taps), the Kaiser window gives the lowest stopband:

| Window | Stopband peak (≥ 4 kHz) |
|---|---|
| Rectangular | −28.7 dB |
| Hann | −53.9 dB |
| Hamming | −55.9 dB |
| Blackman | −57.0 dB |
| **Kaiser, β = 6** | **−65.4 dB** |

![Window comparison](figures/window_comparison.png)

### Why β = 6
A larger β lowers the stopband but widens the transition band. β = 6 keeps the stopband below −60 dB
with a transition band of about 1.2 kHz:

| β | Transition (−1 dB to −60 dB) | Stopband (≥ 4.5 kHz) |
|---|---|---|
| 2 | 588 Hz | −38.0 dB |
| 4 | 878 Hz | −52.3 dB |
| **6** | **1170 Hz** | **−68.1 dB** |
| 8 | 1418 Hz | −84.6 dB |

![Kaiser beta](figures/kaiser_beta.png)

## Results

All times are for filtering the same 1043-sample, 1500 Hz Q15 sine.

### Time domain (convolution)

| Step | Code | Time |
|---|---|---|
| Shift-register delay line | [arduino/fir_basic](arduino/fir_basic/fir_basic.ino) | 40,705 µs (ESP8266) |
| Circular buffer | [arduino/fir_circular](arduino/fir_circular/fir_circular.ino) | 28,814 µs (ESP8266) |
| Circular buffer + symmetry (64 MACs) | [arduino/fir_circular_symmetry](arduino/fir_circular_symmetry/fir_circular_symmetry.ino) | 21,254 µs (ESP8266), 6,702 µs (ESP32) |

### FFT, Arduino (arduinoFFT)

| Method | ESP32 | ESP8266 |
|---|---|---|
| One-shot 2048-point FFT | 4,533 µs | 176,090 µs |
| Overlap-save blocks (FFT 256) | 6,700 µs | 213,393 µs |

The ESP8266 has no FPU, so the float FFT is about 10× slower than convolution there.

### FFT overlap-save on the ESP32 (FFT 256, 127 overlap, 129 new samples per block)

| Step | Code | Time |
|---|---|---|
| Direct DFT/IDFT | [fft_steps/1_direct_dft.c](fft_steps/1_direct_dft.c) | 42,760,778 µs |
| One radix-2 split | [fft_steps/2_radix2_one_stage.c](fft_steps/2_radix2_one_stage.c) | 17,068,206 µs |
| Full radix-2, `cosf`/`sinf` in the loop | [fft_steps/3_radix2_full_cosf.c](fft_steps/3_radix2_full_cosf.c) | 134,630 µs |
| Precomputed twiddle table | [pc_reference/esp32_overlap_save.c](pc_reference/esp32_overlap_save.c) | 13,852 µs |
| + bit shifting, IRAM, flash settings | [esp-idf/float_fft_v3–v5](esp-idf/) | 10,412 → 10,222 → 10,196 µs |
| + 240 MHz CPU | [esp-idf/float_fft_v5.c](esp-idf/float_fft_v5.c) (saturating version: `float_fft_v5_fixed.c`) | **6,794 µs** |
| esp-dsp float FFT (`dsps_fft2r_fc32`) | [esp-idf/float_fft_espdsp_fc32.c](esp-idf/float_fft_espdsp_fc32.c) | **6,436 µs**, max error 1 LSB |
| esp-dsp 16-bit fixed-point FFT (`dsps_fft2r_sc16`) | [esp-idf/fixed_point_sc16_v2.c](esp-idf/fixed_point_sc16_v2.c) | 7,880 µs, max error 213 LSB |

From direct DFT to esp-dsp float FFT, the time dropped by a factor of about 6,600.
The 16-bit fixed-point FFT is slower *and* less accurate than the float one, because esp-dsp halves the data
at each of its 16 stages (forward + inverse), so outputs end up quantized to multiples of 128.

### Accuracy (PC check against the MATLAB reference)

| Implementation | Max error vs MATLAB | Max error vs C convolution |
|---|---|---|
| Convolution (all three Arduino versions) | 3 LSB | — |
| Float FFT versions (steps 1–3, v1–v4, esp-dsp fc32, v5/v6 fixed) | 2–3 LSB | 1 LSB |
| esp-dsp sc16 fixed point (v2) | 213 LSB | 214 LSB |

Details for each folder are in its README.

## Repository layout

| Folder | Contents |
|---|---|
| [matlab/](matlab/) | `filter_visualize.m` (design and figures), `input_ref.m` (test signals and MATLAB reference outputs), `analysis.m` (compares MATLAB and C outputs) |
| [figures/](figures/) | Plots produced by `filter_visualize.m` |
| [test_vectors/](test_vectors/) | Q15 input sines (100 Hz–10 kHz), MATLAB outputs (`output_q15_*`) and C convolution outputs (`output_C_*`) |
| [pc_reference/](pc_reference/) | PC C code: direct convolution and overlap-save FFT with a precomputed twiddle table |
| [arduino/](arduino/) | Time-domain and arduinoFFT / fix_fft sketches |
| [fft_steps/](fft_steps/) | FFT optimization steps 1–3 (PC versions) |
| [esp-idf/](esp-idf/) | ESP-IDF versions: float FFT v1–v6, fixed versions, esp-dsp float and fixed point |
| [docs/](docs/) | Design proposal and optimization report (PDF) |

Notes:
- `fft_steps/3_radix2_full_cosf.c` and `esp-idf/float_fft_espdsp_fc32.c` were rebuilt from the report
  because the original files were lost. Both match the reference on the PC; their board times are the report's figures.
- `float_fft_v5.c` and `float_fft_v6.c` are kept as the originals. They wrap on int16 overflow (12 samples);
  `*_fixed.c` versions saturate instead. See [esp-idf/README.md](esp-idf/README.md).

## How to run
- **MATLAB:** run `matlab/filter_visualize.m`; figures are written to `figures/`.
  Run `input_ref.m` and `analysis.m` from inside `test_vectors/` (they read and write files in the current folder).
- **PC C code:** `gcc -O2 file.c -o prog -lm`, then compare the printed samples with `test_vectors/output_q15_1500Hz.txt`.
- **ESP-IDF:** copy a file from `esp-idf/` over `main/hello_world_main.c` of an ESP-IDF project
  (the esp-dsp versions need the `espressif/esp-dsp` component). Use 240 MHz CPU and 80 MHz flash for the report timings.
- **Arduino:** open the sketch folder in the Arduino IDE (`arduinoFFT` / `fix_fft` libraries where needed).
