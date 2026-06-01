clear;
clc;
close all;

SDS = 3;
tissueType = 'adult_head';
plotChannelIdx = [1 2];

[dHbR_031, dHbO_031, fig031] = CalcNIRS( ...
    'FN_031_V2_Postdose2_Nback.mat', ...
    SDS, ...
    tissueType, ...
    plotChannelIdx, ...
    'ExtinctionCoefficientsData.csv', ...
    'DPFperTissue.txt', ...
    'RelativeDPFCoefficients.csv');

[dHbR_032, dHbO_032, fig032] = CalcNIRS( ...
    'FN_032_V1_Postdose1_Nback.mat', ...
    SDS, ...
    tissueType, ...
    plotChannelIdx, ...
    'ExtinctionCoefficientsData.csv', ...
    'DPFperTissue.txt', ...
    'RelativeDPFCoefficients.csv');
% Neurophotonics HW1 - FFT and SNR analysis
% This part analyzes Channel 1 from the first input file

% Load the first data file again to get the time vector
data031 = load('FN_031_V2_Postdose2_Nback.mat');
t = data031.t;

% Select HbO signal from Channel 1 of the first file
signal = dHbO_031(:, 1);

% Calculate sampling frequency
dt = mean(diff(t));
Fs = 1 / dt;

% Number of samples
N = length(signal);

% Compute Fourier Transform
Y = fft(signal);

% Compute one-sided magnitude spectrum
P2 = abs(Y / N);
P1 = P2(1:floor(N/2)+1);
P1(2:end-1) = 2 * P1(2:end-1);

% Create frequency axis
f = Fs * (0:floor(N/2)) / N;

% Plot Fourier spectrum
figure;
plot(f, P1, 'k', 'LineWidth', 1.2);
xlabel('Frequency [Hz]');
ylabel('Magnitude');
title('Fourier Spectrum - Channel 1');
grid on;
xlim([0 5]);

% Find heartbeat peak in physiological range
heartRange = (f >= 0.5) & (f <= 2.5);
[signalPeak, idxPeak] = max(P1(heartRange));

heartFreqs = f(heartRange);
heartFreq = heartFreqs(idxPeak);

% Calculate noise as average magnitude above 2.5 Hz
noiseRange = f > 2.5;
noiseLevel = mean(P1(noiseRange));

% Calculate SNR
SNR = signalPeak / noiseLevel;

% Display final results
disp('FFT and SNR calculation completed');
disp(['Sampling frequency: ', num2str(Fs), ' Hz']);
disp(['Heartbeat frequency: ', num2str(heartFreq), ' Hz']);
disp(['Signal peak: ', num2str(signalPeak)]);
disp(['Noise level: ', num2str(noiseLevel)]);
disp(['SNR: ', num2str(SNR)]);