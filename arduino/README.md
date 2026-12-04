# FIR implementations (Arduino sketches)

128-tap Kaiser low-pass FIR (0–3 kHz, Fs = 52.1 kHz, β = 6), Q15 coefficients
`B[n] = round(fir1(127, 3000/26050, kaiser(128,6)) * 32768)`.
Every sketch filters the same 1043-sample, 1500 Hz Q15 sine (`input_q15_1500Hz.txt`)
and prints the time measured with `micros()`.

## Measured execution times (from the report) and the code for each

| Report entry | ESP32-WROOM | ESP8266 | Code |
|---|---|---|---|
| Linear convolution | 6,702 µs | 21,241 µs | [fir_circular_symmetry](fir_circular_symmetry/fir_circular_symmetry.ino) |
| One-shot FFT filtering | 4,533 µs | 176,090 µs | [fft_oneshot_arduinoFFT](fft_oneshot_arduinoFFT/fft_oneshot_arduinoFFT.ino): one 2048-point FFT over the whole input |
| Block-based FFT filtering | 6,700 µs | 213,393 µs | [fft_block_arduinoFFT](fft_block_arduinoFFT/fft_block_arduinoFFT.ino): overlap-save, FFT 256, blocks of 129 |

The ESP8266 has no hardware floating-point unit. That's why both float FFT versions are about
10× slower than convolution on it, while on the ESP32 all three are within a few milliseconds.

## Time-domain optimization steps (ESP8266)

| Sketch | Method | Multiplies / sample | Execution time |
|---|---|---|---|
| [fir_basic](fir_basic/fir_basic.ino) | Shift-register delay line + convolution | 128 | 40,705 µs |
| [fir_circular](fir_circular/fir_circular.ino) | Circular buffer (no shifting loop) | 128 | 28,814 µs |
| [fir_circular_symmetry](fir_circular_symmetry/fir_circular_symmetry.ino) | Circular buffer + coefficient symmetry | 64 | 21,254 µs |
