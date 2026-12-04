# Time-domain FIR implementations (Arduino sketches)

128-tap Kaiser low-pass FIR (0–3 kHz, Fs = 52.1 kHz, β = 6), Q15 coefficients
`B[n] = round(fir1(127, 3000/26050, kaiser(128,6)) * 32768)`.
Every sketch filters the same 1043-sample, 1500 Hz Q15 sine (`input_q15_1500Hz.txt`)
and prints the time measured with `micros()`.

The times below were most likely measured on the ESP8266. The symmetry figure (21,254 µs) is
almost the same as the report's "Linear Convolution, ESP8266: 21,241 µs".

## Measured execution times (from the report) and the code for each

| Report entry | ESP32-WROOM | ESP8266 | Code |
|---|---|---|---|
| Linear convolution | 6,702 µs | 21,241 µs | [fir_circular_symmetry](fir_circular_symmetry/fir_circular_symmetry.ino) (original: `sketch_apr20a`) |
| One-shot FFT filtering | 4,533 µs | 176,090 µs | [fft_oneshot_arduinoFFT](fft_oneshot_arduinoFFT/fft_oneshot_arduinoFFT.ino): one 2048-point FFT over the whole input |
| Block-based FFT filtering | 6,700 µs | 213,393 µs | [fft_block_arduinoFFT](fft_block_arduinoFFT/fft_block_arduinoFFT.ino) (original: `sketch_apr23c`): overlap-save, FFT 256, blocks of 129 |

Fixed-point (8-bit) experiments with the `fix_fft` library (no timing results in the report):

| Sketch | What it is |
|---|---|
| [fix_fft_test](fix_fft_test/fix_fft_test.ino) | Library check: 128-point FFT of a sine at bin 8, expect a single peak at bin 8 |
| [fft_block_fixfft_int8](fft_block_fixfft_int8/fft_block_fixfft_int8.ino) | Overlap-save filter in int8 (FFT 256, blocks of 128). Not accurate: Q15 input and coefficients are clipped to ±127, and the forward FFT divides by 256. See the header comment. |

The ESP8266 has no hardware floating-point unit. That's why both float FFT versions are about
10× slower than convolution on it, while on the ESP32 all three are within a few milliseconds.

## Time-domain optimization steps

| Sketch | Method | Multiplies / sample | Execution time |
|---|---|---|---|
| [fir_basic](fir_basic/fir_basic.ino) | Shift-register delay line + convolution | 128 | 40,705 µs |
| [fir_circular](fir_circular/fir_circular.ino) | Circular buffer (no shifting loop) | 128 | 28,814 µs |
| [fir_circular_symmetry](fir_circular_symmetry/fir_circular_symmetry.ino) | Circular buffer + coefficient symmetry | 64 | 21,254 µs |

Run on a PC with the same input, all three give the same output, within 3 LSB of the MATLAB reference
`output_q15_1500Hz.txt` (average error 0.915 LSB).

## Fix in `fir_circular_symmetry`
In the original version, `index2 = head + 1` was not wrapped. When `head == 127`,
the first loop pass read `x[128]`, one element past the end of the buffer.
Whatever sat in memory after `x[]` was then treated as a sample, once every 128 samples.
In a PC test with non-zero data after the buffer, this caused errors of up to 3140 LSB.
The sketch now wraps `index2` to 0 before the loop. The sum `x[index1] + x[index2]`
is also cast to `int32_t`, so it can't overflow on 16-bit-`int` boards such as AVR.
The 21,254 µs figure was measured before this fix. The fix adds one compare per sample,
so the time should barely change, but it is worth re-measuring.
