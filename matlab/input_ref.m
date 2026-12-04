test_freqs = [100,1500,2500,3000,3500,5000,10000]; 

Fs = 52.1e3;
N  = 127;
Fc = 3e3;
beta = 6;

b = fir1(N, Fc/(Fs/2), 'low', kaiser(N+1,beta));

t = 0:1/Fs:0.02;   % Time vector (20ms)

for k = 1:length(test_freqs)
    f = test_freqs(k);
    x = sin(2*pi*f*t); % Input signal
    x_q15 = int16(round(x * 32767)); % Convert to Q15
    x_q15_float = double(x_q15) / 32767;
    y = filter(b,1,x_q15_float); % Filter output 
    y_q15 = int16(round(y * 32767));

    % Save files
    in_file_q15  = sprintf('input_q15_%dHz.txt', f);
    out_file_q15 = sprintf('output_q15_%dHz.txt', f);
    
    writematrix(x_q15(:), in_file_q15);
    writematrix(y_q15(:), out_file_q15);

end