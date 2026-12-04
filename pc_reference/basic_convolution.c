#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <math.h>

#define N 128  // Number of taps
void run_test(int freq);
//coefficients
const int16_t B[128] = {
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

// Buffer to hold N samples
int16_t x[N] = {0};

// FIR filter function
int32_t fir_basic(int16_t input)
{
    int32_t y = 0;
    int i;

    for (i = N - 1; i > 0; i--) // Shift samples to the right 
    {
        x[i] = x[i - 1];
    }
    x[0] = input; // Insert new sample
    for (i = 0; i < N; i++) // Convolution
    {
        y += (int32_t)B[i] * x[i];
    }
    y = y >> 15;     //  Scaling back to Q15
    if(y > 32767) y = 32767;   // prevent overflow
    if(y < -32768) y = -32768;
    
    return (int16_t)y;
}
int count_file(const char *name)
{
    FILE *fp = fopen(name, "r");
    if (!fp) return -1;

    int count = 0;
    int16_t temp;
    while (fscanf(fp, "%hd", &temp) != EOF)
        count++;
    fclose(fp);
    return count;
}

int load_file_int(const char *name, int16_t *buf)
{
    FILE *fp = fopen(name, "r");
    if (!fp) return -1;

    int i = 0;
    while (fscanf(fp, "%hd", &buf[i]) != EOF )
        i++;

    fclose(fp);
    return i;
}

//Test Program
    int main()
{
    int test_freqs[] = {100,1500,2500,3000,3500,5000,10000};
    int num_tests = sizeof(test_freqs)/sizeof(test_freqs[0]);

    for(int i = 0; i < num_tests; i++)
    {
        run_test(test_freqs[i]);
    }

    return 0;
}

void run_test(int freq)
{
    char input_file[64];
    char q15_file[64];
    char out_file[64];

    sprintf(input_file, "input_q15_%dHz.txt", freq);
    sprintf(q15_file,  "output_q15_%dHz.txt", freq);
    sprintf(out_file,  "output_C_%dHz.txt", freq);

    int len = count_file(input_file);

    int16_t *input  = malloc(len * sizeof(int16_t));
    int16_t *f_q15  = malloc(len * sizeof(int16_t));
    int16_t *output = malloc(len * sizeof(int16_t));

    load_file_int(input_file, input);
    load_file_int(q15_file, f_q15);


    // reset FIR buffer before each test
    for(int i = 0; i < N; i++) x[i] = 0;

    for(int i = 0; i < len; i++)
        output[i] = fir_basic(input[i]);

    FILE *fout = fopen(out_file, "w");
    for(int i = 0; i < len; i++)
        fprintf(fout, "%d\n", output[i]);
    fclose(fout);

    // Analysis 
    int32_t imple_max__err = 0;
    int32_t imple_sum_err = 0;
    
    float imple_max__err_0 = 0;
    float imple_sum_err_0 = 0;
    
    double signal = 0;
    double noise  = 0;
    double in_energy = 0;
    double out_energy = 0;

    for(int i = 0; i < len; i++)
    {
       int32_t imple_err = output[i] - f_q15[i];
       int32_t abs_imple_err = abs(imple_err);
       imple_sum_err += abs_imple_err;

       // Max error
        if(abs_imple_err > imple_max__err)
            imple_max__err = abs_imple_err;
        
       // SNR
        signal += f_q15[i] * f_q15[i];
        noise  += (output[i] - f_q15[i]) * (output[i] - f_q15[i]);
      // Gain calculation
        in_energy  += input[i]*input[i];
        out_energy += output[i]*output[i];
    }

    double snr = 10 * log10(signal / noise);
    double gain = sqrt(out_energy / in_energy);
    //  RESULTS 
    printf("\n FIR VERIFICATION for%d Hz \n", freq);
    printf("Samples          : %d\n", len);

    printf("\n Error \n");
    printf("Max Implementation Error        : %d\n", imple_max__err);
    printf("Average Implementation Error    : %f\n", (float)imple_sum_err / len);
  
    printf("SNR              : %.2f dB\n", snr);
    printf("Gain             : %d Hz = %.4f\n", freq, gain);
    

    free(input);
    free(f_q15);  
    free(output);
}








   