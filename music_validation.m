clear; clc; close all;
rng(1);

%% Parameters
M = 8;                  % Number of antennas
N = 10;                 % Received samples per antenna
d_over_lambda = 0.5;     % Half-wavelength antenna spacing
true_angle = -60;        % Degrees from array broadside
SNR_dB = 10;           % Start noiseless; then try 20, 10, and 0

scan_angles = -90:0.1:90;
antenna_indices = (0:M-1).';

%% Generate a single arriving signal
% Broadside convention: 0 degrees is perpendicular to the array.
steering = @(theta) exp(-1j * 2*pi * d_over_lambda * antenna_indices * sind(theta));

% Unit-power QPSK samples
symbols = exp(1j * (pi/4 + (pi/2)*randi([0 3], 1, N)));

% Each antenna receives the same signal with a different phase.
X_clean = steering(true_angle) * symbols;

noise_power = 10^(-SNR_dB/10);
noise = sqrt(noise_power/2) * (randn(M, N) + 1j*randn(M, N));

X = X_clean + noise;

%% Estimate spatial covariance
R = (X * X') / N;

%% Separate signal and noise subspaces
[eigenvectors, eigenvalues] = eig(R);
[~, order] = sort(real(diag(eigenvalues)), 'descend');
eigenvectors = eigenvectors(:, order);

% This validation case has one arriving path.
num_paths = 1;
En = eigenvectors(:, num_paths+1:end);

%% Calculate MUSIC spectrum
A_scan = steering(scan_angles);
denominator = sum(abs(En' * A_scan).^2, 1);

P_music = 1 ./ max(denominator, 1e-12);
P_music = P_music / max(P_music);
P_dB = 10*log10(P_music);

[~, peak_index] = max(P_music);
estimated_angle = scan_angles(peak_index);

%% Display results
fprintf('True angle:      %.2f degrees\n', true_angle);
fprintf('Estimated angle: %.2f degrees\n', estimated_angle);
fprintf('Absolute error:  %.2f degrees\n', abs(estimated_angle - true_angle));

figure;
plot(scan_angles, P_dB, 'b', 'LineWidth', 1.5);
hold on;
xline(true_angle, '--r', 'True angle', 'LineWidth', 1.3);
grid on;
xlabel('Angle from broadside (degrees)');
ylabel('Normalized MUSIC spectrum (dB)');
title(sprintf('Single-path MUSIC: %d antennas, %d samples', M, N));
xlim([-90 90]);
ylim([-60 0]);
legend('MUSIC spectrum', 'True angle', 'Location', 'best');