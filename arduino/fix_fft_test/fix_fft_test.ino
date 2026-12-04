/*
 * fix_fft library check (8-bit fixed-point FFT)
 * 128-point FFT of a sine at exactly bin 8 (8 cycles in 128 samples, amplitude 100).
 * Expected: a peak at bin 8, near zero elsewhere. Not part of the filter itself.
 * Needs the fix_fft library (Arduino library fix_fft).
 */
#include <Arduino.h>
#include "fix_fft.h"

#define FFT_N 128
#define LOG2_FFT_N 7   // 2^7 = 128

int8_t real[FFT_N];
int8_t imag[FFT_N];

void setup() {
  Serial.begin(115200);
  delay(1000);

  
  for (int i = 0; i < FFT_N; i++) {
    float angle = 2.0 * PI * 8.0 * i / FFT_N;
    float s = 100.0 * sin(angle);   // stay within -128 to 127
    real[i] = (int8_t)s;
    imag[i] = 0;
  }

  Serial.println("Input samples:");
  for (int i = 0; i < FFT_N; i++) {
    Serial.print((int)real[i]);
    Serial.print(" ");
  }
  Serial.println();

  // Run FFT
   fix_fft( real,  imag ,  7 , 0);

  Serial.println("\nFFT Magnitudes:");
  for (int i = 0; i < FFT_N / 2; i++) {
    int16_t re = real[i];
    int16_t im = imag[i];
    int16_t mag = sqrt(re * re + im * im);

    Serial.print("Bin ");
    Serial.print(i);
    Serial.print(": ");
    Serial.println(mag);
  }
}

void loop() {
}
