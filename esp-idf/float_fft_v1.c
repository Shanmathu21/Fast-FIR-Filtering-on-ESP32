/*
 * Float FFT FIR filtering on ESP32 (ESP-IDF), version 1
 * Overlap-save: FFT 256, 127-sample overlap, 129 new samples per block.
 * - Twiddle factors computed once at start-up (prepare_twiddles)
 * - Bit-reverse table computed once at start-up (prepare_bitrev)
 * - Timing with esp_timer_get_time() around each block
 * Compared with ../pc_reference/esp32_overlap_save.c: also clears x_imag[idx] correctly for every sample.
 */
#include <stdio.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include "esp_timer.h"

#define INPUT_LEN     1043
#define N 128
#define FFT_SIZE  256
#define Half (FFT_SIZE / 2)
#define OVERLAP       (N - 1)
#define BLOCK_SIZE    (FFT_SIZE - N + 1)
#define PI 3.14159265358979323846
#define FFT_LOG2 8

static const int16_t B[N] = {
       -2,     -2,     -1,      1,      3,      6,      9,     11,     12,
       11,      8,      3,     -5,    -14,    -23,    -31,    -36,    -36,
      -31,    -19,     -2,     20,     43,     65,     81,     88,     82,
       64,     32,    -11,    -59,   -108,   -149,   -175,   -180,   -159,
     -111,    -39,     51,    148,    240,    312,    350,    344,    286,
      177,     23,   -162,   -356,   -536,   -672,   -736,   -705,   -563,
     -301,     77,    555,   1107,   1696,   2282,   2818,   3265,   3584,
     3751,   3751,   3584,   3265,   2818,   2282,   1696,   1107,    555,
       77,   -301,   -563,   -705,   -736,   -672,   -536,   -356,   -162,
       23,    177,    286,    344,    350,    312,    240,    148,     51,
      -39,   -111,   -159,   -180,   -175,   -149,   -108,    -59,    -11,
       32,     64,     82,     88,     81,     65,     43,     20,     -2,
      -19,    -31,    -36,    -36,    -31,    -23,    -14,     -5,      3,
        8,     11,     12,     11,      9,      6,      3,      1,     -1,
       -2,     -2
};

static const int16_t input[INPUT_LEN] = {
    0, 5895, 11598, 16922, 21694, 25758, 28982, 31260,
    32517, 32713, 31842, 29931, 27044, 23274, 18745, 13604,
    8019, 2172, -3746, -9541, -15025, -20019, -24359, -27905,
    -30540, -32178, -32766, -32284, -30749, -28211, -24752, -20485,
    -15550, -10107, -4334, 1580, 7443, 13062, 18256, 22853,
    26705, 29685, 31697, 32674, 32585, 31432, 29254, 26121,
    22135, 17427, 12150, 6477, 593, -5311, -11042, -16412,
    -21247, -25388, -28701, -31077, -32439, -32742, -31977, -30168,
    -27374, -23688, -19228, -14141, -8592, -2763, 3156, 8973,
    14496, 19547, 23959, 27590, 30320, 32061, 32755, 32380,
    30949, 28508, 25136, 20944, 16069, 10669, 4921, -988,
    -6864, -12517, -17760, -22425, -26357, -29430, -31541, -32624,
    -32642, -31594, -29516, -26474, -22568, -17926, -12699, -7057,
    -1185, 4725, 10482, 15896, 20792, 25009, 28410, 30884,
    32350, 32760, 32101, 30394, 27696, 24093, 19705, 14673,
    9163, 3353, -2566, -8401, -13962, -19068, -23551, -27265,
    -30090, -31933, -32733, -32466, -31139, -28795, -25512, -21397,
    -16583, -11228, -5506, 395, 6283, 11967, 17259, 21989,
    26001, 29164, 31376, 32563, 32688, 31746, 29768, 26819,
    22994, 18419, 13243, 7635, 1777, -4138, -9919, -15375,
    -20330, -24622, -28110, -30681, -32250, -32767, -32214, -30611,
    -28008, -24491, -20175, -15201, -9730, -3942, 1975, 7827,
    13424, 18582, 23135, 26932, 29851, 31795, 32701, 32541,
    31318, 29074, 25880, 21842, 17091, 11783, 6089, 198,
    -5701, -11413, -16753, -21546, -25636, -28889, -31200, -32492,
    -32724, -31888, -30011, -27155, -23413, -18907, -13783, -8210,
    -2369, 3550, 9352, 14849, 19862, 24227, 27801, 30467,
    32140, 32763, 32318, 30817, 28311, 24881, 20639, 15723,
    10295, 4530, -1383, -7250, -12881, -18091, -22711, -26590,
    -29601, -31646, -32658, -32605, -31487, -29342, -26239, -22280,
    -17594, -12334, -6671, -790, 5116, 10856, 16241, 21096,
    25263, 28605, 31013, 32410, 32749, 32019, 30244, 27483,
    23824, 19388, 14319, 8783, 2960, -2960, -8783, -14319,
    -19388, -23824, -27483, -30244, -32019, -32749, -32410, -31013,
    -28605, -25263, -21096, -16241, -10856, -5116, 790, 6671,
    12334, 17594, 22280, 26239, 29342, 31487, 32605, 32658,
    31646, 29601, 26590, 22711, 18091, 12881, 7250, 1383,
    -4530, -10295, -15723, -20639, -24881, -28311, -30817, -32318,
    -32763, -32140, -30467, -27801, -24227, -19862, -14849, -9352,
    -3550, 2369, 8210, 13783, 18907, 23413, 27155, 30011,
    31888, 32724, 32492, 31200, 28889, 25636, 21546, 16753,
    11413, 5701, -198, -6089, -11783, -17091, -21842, -25880,
    -29074, -31318, -32541, -32701, -31795, -29851, -26932, -23135,
    -18582, -13424, -7827, -1975, 3942, 9730, 15201, 20175,
    24491, 28008, 30611, 32214, 32767, 32250, 30681, 28110,
    24622, 20330, 15375, 9919, 4138, -1777, -7635, -13243,
    -18419, -22994, -26819, -29768, -31746, -32688, -32563, -31376,
    -29164, -26001, -21989, -17259, -11967, -6283, -395, 5506,
    11228, 16583, 21397, 25512, 28795, 31139, 32466, 32733,
    31933, 30090, 27265, 23551, 19068, 13962, 8401, 2566,
    -3353, -9163, -14673, -19705, -24093, -27696, -30394, -32101,
    -32760, -32350, -30884, -28410, -25009, -20792, -15896, -10482,
    -4725, 1185, 7057, 12699, 17926, 22568, 26474, 29516,
    31594, 32642, 32624, 31541, 29430, 26357, 22425, 17760,
    12517, 6864, 988, -4921, -10669, -16069, -20944, -25136,
    -28508, -30949, -32380, -32755, -32061, -30320, -27590, -23959,
    -19547, -14496, -8973, -3156, 2763, 8592, 14141, 19228,
    23688, 27374, 30168, 31977, 32742, 32439, 31077, 28701,
    25388, 21247, 16412, 11042, 5311, -593, -6477, -12150,
    -17427, -22135, -26121, -29254, -31432, -32585, -32674, -31697,
    -29685, -26705, -22853, -18256, -13062, -7443, -1580, 4334,
    10107, 15550, 20485, 24752, 28211, 30749, 32284, 32766,
    32178, 30540, 27905, 24359, 20019, 15025, 9541, 3746,
    -2172, -8019, -13604, -18745, -23274, -27044, -29931, -31842,
    -32713, -32517, -31260, -28982, -25758, -21694, -16922, -11598,
    -5895, 0, 5895, 11598, 16922, 21694, 25758, 28982,
    31260, 32517, 32713, 31842, 29931, 27044, 23274, 18745,
    13604, 8019, 2172, -3746, -9541, -15025, -20019, -24359,
    -27905, -30540, -32178, -32766, -32284, -30749, -28211, -24752,
    -20485, -15550, -10107, -4334, 1580, 7443, 13062, 18256,
    22853, 26705, 29685, 31697, 32674, 32585, 31432, 29254,
    26121, 22135, 17427, 12150, 6477, 593, -5311, -11042,
    -16412, -21247, -25388, -28701, -31077, -32439, -32742, -31977,
    -30168, -27374, -23688, -19228, -14141, -8592, -2763, 3156,
    8973, 14496, 19547, 23959, 27590, 30320, 32061, 32755,
    32380, 30949, 28508, 25136, 20944, 16069, 10669, 4921,
    -988, -6864, -12517, -17760, -22425, -26357, -29430, -31541,
    -32624, -32642, -31594, -29516, -26474, -22568, -17926, -12699,
    -7057, -1185, 4725, 10482, 15896, 20792, 25009, 28410,
    30884, 32350, 32760, 32101, 30394, 27696, 24093, 19705,
    14673, 9163, 3353, -2566, -8401, -13962, -19068, -23551,
    -27265, -30090, -31933, -32733, -32466, -31139, -28795, -25512,
    -21397, -16583, -11228, -5506, 395, 6283, 11967, 17259,
    21989, 26001, 29164, 31376, 32563, 32688, 31746, 29768,
    26819, 22994, 18419, 13243, 7635, 1777, -4138, -9919,
    -15375, -20330, -24622, -28110, -30681, -32250, -32767, -32214,
    -30611, -28008, -24491, -20175, -15201, -9730, -3942, 1975,
    7827, 13424, 18582, 23135, 26932, 29851, 31795, 32701,
    32541, 31318, 29074, 25880, 21842, 17091, 11783, 6089,
    198, -5701, -11413, -16753, -21546, -25636, -28889, -31200,
    -32492, -32724, -31888, -30011, -27155, -23413, -18907, -13783,
    -8210, -2369, 3550, 9352, 14849, 19862, 24227, 27801,
    30467, 32140, 32763, 32318, 30817, 28311, 24881, 20639,
    15723, 10295, 4530, -1383, -7250, -12881, -18091, -22711,
    -26590, -29601, -31646, -32658, -32605, -31487, -29342, -26239,
    -22280, -17594, -12334, -6671, -790, 5116, 10856, 16241,
    21096, 25263, 28605, 31013, 32410, 32749, 32019, 30244,
    27483, 23824, 19388, 14319, 8783, 2960, -2960, -8783,
    -14319, -19388, -23824, -27483, -30244, -32019, -32749, -32410,
    -31013, -28605, -25263, -21096, -16241, -10856, -5116, 790,
    6671, 12334, 17594, 22280, 26239, 29342, 31487, 32605,
    32658, 31646, 29601, 26590, 22711, 18091, 12881, 7250,
    1383, -4530, -10295, -15723, -20639, -24881, -28311, -30817,
    -32318, -32763, -32140, -30467, -27801, -24227, -19862, -14849,
    -9352, -3550, 2369, 8210, 13783, 18907, 23413, 27155,
    30011, 31888, 32724, 32492, 31200, 28889, 25636, 21546,
    16753, 11413, 5701, -198, -6089, -11783, -17091, -21842,
    -25880, -29074, -31318, -32541, -32701, -31795, -29851, -26932,
    -23135, -18582, -13424, -7827, -1975, 3942, 9730, 15201,
    20175, 24491, 28008, 30611, 32214, 32767, 32250, 30681,
    28110, 24622, 20330, 15375, 9919, 4138, -1777, -7635,
    -13243, -18419, -22994, -26819, -29768, -31746, -32688, -32563,
    -31376, -29164, -26001, -21989, -17259, -11967, -6283, -395,
    5506, 11228, 16583, 21397, 25512, 28795, 31139, 32466,
    32733, 31933, 30090, 27265, 23551, 19068, 13962, 8401,
    2566, -3353, -9163, -14673, -19705, -24093, -27696, -30394,
    -32101, -32760, -32350, -30884, -28410, -25009, -20792, -15896,
    -10482, -4725, 1185, 7057, 12699, 17926, 22568, 26474,
    29516, 31594, 32642, 32624, 31541, 29430, 26357, 22425,
    17760, 12517, 6864, 988, -4921, -10669, -16069, -20944,
    -25136, -28508, -30949, -32380, -32755, -32061, -30320, -27590,
    -23959, -19547, -14496, -8973, -3156, 2763, 8592, 14141,
    19228, 23688, 27374, 30168, 31977, 32742, 32439, 31077,
    28701, 25388, 21247, 16412, 11042, 5311, -593, -6477,
    -12150, -17427, -22135, -26121, -29254, -31432, -32585, -32674,
    -31697, -29685, -26705, -22853, -18256, -13062, -7443, -1580,
    4334, 10107, 15550, 20485, 24752, 28211, 30749, 32284,
    32766, 32178, 30540, 27905, 24359, 20019, 15025, 9541,
    3746, -2172, -8019, -13604, -18745, -23274, -27044, -29931,
    -31842, -32713, -32517, -31260, -28982, -25758, -21694, -16922,
    -11598, -5895, 0
};

static float h_real[FFT_SIZE];
static float h_imag[FFT_SIZE];

static float x_real[FFT_SIZE];
static float x_imag[FFT_SIZE];

static float tw_real[FFT_SIZE / 2];
static float tw_imag[FFT_SIZE / 2];

static int16_t overlapBuf[OVERLAP];
static int16_t inputBlock[BLOCK_SIZE];
static int16_t outputBlock[BLOCK_SIZE];

static uint16_t bitrev[FFT_SIZE];

static int inputCount = 0;
int count = INPUT_LEN/BLOCK_SIZE;
static int64_t totalBlockTimeUs = 0;

static inline int16_t sat16_round(float x)

{
    if (x > 32767.0f) {
        return 32767;
    }

    if (x < -32768.0f) {
        return -32768;
    }

    return (int16_t)lrintf(x);
}

static void prepare_twiddles(void)
{
    for (int i = 0; i < FFT_SIZE / 2; i++) {
        float angle = -2.0f * PI * i / FFT_SIZE;

        tw_real[i] = cosf(angle);
        tw_imag[i] = sinf(angle);
    }
}

static unsigned int bit_reverse(unsigned int x, int log2n)
{
    unsigned int n = 0;

    for (int i = 0; i < log2n; i++) {
        n <<= 1;
        n |= (x & 1);
        x >>= 1;
    }

    return n;
}

static void prepare_bitrev(void)
{
    for (int i = 0; i < FFT_SIZE; i++) {
        bitrev[i] = bit_reverse(i, FFT_LOG2);
    }
}

static void radix2_fft (float real[], float imag[] ){
    // bit reversal
    for (int i = 0; i < FFT_SIZE; i++) {
        int j = bitrev[i];

        if (i < j) {
            float tr = real[i];
            float ti = imag[i];

            real[i] = real[j];
            imag[i] = imag[j];

            real[j] = tr;
            imag[j] = ti;
        }
    }
    // radix-2 butterfly stages
    for (int i = 0; i < FFT_LOG2; i++) {    // no of raddix  loops
        int b = 1 << (i + 1);;
        int half_b =b/2;
        for (int k = 0; k < FFT_SIZE; k += b) {   // no of internal connection blocks in one raddix loop
           for (int j = 0; j < half_b ; j += 1) {
            int tw_step = FFT_SIZE / b;
            int tw_index = j * tw_step;
            float W_real = tw_real[tw_index];
            float W_imag = tw_imag[tw_index];

            int index1 = k +j ;
            int index2 = k +j+ half_b;

            float even_real = real[index1];
            float even_imag = imag[index1];

            float odd_real = real[index2];
            float odd_imag = imag[index2];


            float T_real = W_real *odd_real - W_imag * odd_imag;
            float T_imag = W_real *odd_imag + W_imag * odd_real;

            real[index1] = even_real + T_real;
            imag[index1] = even_imag + T_imag;

            real[index2] = even_real - T_real;
            imag[index2] = even_imag - T_imag;
           }
        }
    }

}

static void radix2_ifft (float real[], float imag[] ){
    // radix-2 butterfly stages
    for (int i = 0; i < FFT_LOG2; i++) {    // no of raddix  loops
        int b = 1 << (FFT_LOG2 - i);
        int half_b =b/2;
        for (int k = 0; k <FFT_SIZE; k += b) {   // no of internal connection blocks in one raddix loop
           for (int j = 0; j < half_b ; j += 1) {

            int tw_step = FFT_SIZE / b;
            int tw_index = j * tw_step;
            float W_real = tw_real[tw_index];
            float W_imag = - tw_imag[tw_index];

            int index1 = k +j ;
            int index2 = k +j+ half_b;

            float even_real = real[index1];
            float even_imag = imag[index1];

            float odd_real = real[index2];
            float odd_imag = imag[index2];

            real[index1] = even_real + odd_real;
            imag[index1] = even_imag + odd_imag;

            float o_re = even_real - odd_real;
            float o_im = even_imag - odd_imag;

            real[index2]= W_real *o_re - W_imag * o_im;
            imag[index2]= W_real *o_im + W_imag * o_re;
           }
        }
    }

    // bit reversal
    for (int i = 0; i < FFT_SIZE; i++) {
        int j = bitrev[i];

        if (i < j) {
            float tr = real[i];
            float ti = imag[i];

            real[i] = real[j];
            imag[i] = imag[j];

            real[j] = tr;
            imag[j] = ti;
        }
    }
        for (int i = 0; i < FFT_SIZE; i++) {
            real[i] /= FFT_SIZE;
            imag[i] /= FFT_SIZE;
        }
}

static void prepare_filter_fft(void)
{
    for (int i = 0; i < N; i++) {
        h_real[i] = (float)B[i] / 32768.0f;
        h_imag[i] = 0;
    }

    radix2_fft(h_real, h_imag);
}

static void update_overlap_buffer(void)
{

       // BLOCK_SIZE = 129
       // OVERLAP    = 127
       // For next block, we need the last 127 samples of the current input block.
    for (int i = 0; i < OVERLAP; i++) {
        overlapBuf[i] = inputBlock[BLOCK_SIZE - OVERLAP + i];
    }
}

static void process_fft_block(int validSamplesToPrint)
{
    int64_t tStart = esp_timer_get_time();
    for (int i = 0; i < OVERLAP; i++) {
        x_real[i]  = (float)overlapBuf[i];
        x_imag[i] =0;
    }

     for (int i = 0; i < BLOCK_SIZE; i++) {
        int idx = OVERLAP + i;
        x_real[ idx]     = (float)inputBlock[i];
        x_imag[idx] =0;
    }
    radix2_fft(x_real, x_imag);

    for (int k = 0; k < FFT_SIZE; k++) {
        float h_real_k = h_real[k];
        float h_imag_k = h_imag[k];
        float x_real_k = x_real[k];
        float x_imag_k = x_imag[k];

        x_real[k] = h_real_k * x_real_k - h_imag_k * x_imag_k;
        x_imag[k] = h_real_k * x_imag_k + h_imag_k * x_real_k;
    }


    radix2_ifft(x_real, x_imag);

    for (int i = 0; i < BLOCK_SIZE; i++) {
        outputBlock[i] = sat16_round(x_real[OVERLAP + i] );
    }
      int64_t tEnd = esp_timer_get_time();
      totalBlockTimeUs += (tEnd - tStart);


     for (int i = 0; i < validSamplesToPrint; i++) {
     // printf("%d \n", outputBlock[i]);
    }
    update_overlap_buffer();
}

static void process_full_blocks(void)
{
    int index = 0;

    for (int k = 0; k < count; k++) {

        for (int i = 0; i < BLOCK_SIZE; i++) {
            inputBlock[i] = input[index + i];
        }

        process_fft_block(BLOCK_SIZE);

        index += BLOCK_SIZE;
        inputCount += BLOCK_SIZE;
    }
}

static void flush_last_block(void)
{
    int validSamples = INPUT_LEN - inputCount;

    if (validSamples > 0) {

        for (int i = 0; i < validSamples; i++) {
            inputBlock[i] = input[inputCount + i];
        }

        for (int i = validSamples; i < BLOCK_SIZE; i++) {
            inputBlock[i] = 0;
        }

        process_fft_block(validSamples);
    }
}

int app_main(void)
{
    prepare_twiddles();
    prepare_bitrev();
    prepare_filter_fft();
    process_full_blocks();
    flush_last_block();

    printf("Total block time us : %lld\n", (long long)totalBlockTimeUs);
        return(0);
    }
