clear; clc; close all;
rng(2);

%% Parameters
M = 8;                    % Total antennas
N = 10;                   % Samples per antenna
d_over_lambda = 0.5;

direct_angle = 20;         % Degrees from broadside
reflection_angle = -35;

reflection_amplitude = 1.5; % Relative to direct-path amplitude
reflection_phase = 30;      % Relative phase in degrees

SNR_dB = 0;              % First validate noiseless; then try 20

num_paths = 2;             % Known physical path count for this test
num_subarrays = 2;
L = M - num_subarrays + 1; % Antennas in each subarray: 7

scan_angles = -90:0.1:90;

%% Generate coherent direct and reflected signals
m = (0:M-1).';

steering = @(theta) exp(-1j * 2*pi * d_over_lambda * m * sind(theta));

% Unit-power QPSK samples
s = exp(1j * (pi/4 + (pi/2)*randi([0 3], 1, N)));

% Complex reflection coefficient
alpha = reflection_amplitude * exp(1j*deg2rad(reflection_phase));

X_direct = steering(direct_angle) * s;

% SAME samples as the direct path: coherent multipath
X_reflection = alpha * steering(reflection_angle) * s;

X_clean = X_direct + X_reflection;

% SNR is defined relative to direct-path power per antenna.
noise_power = 10^(-SNR_dB/10);
noise = sqrt(noise_power/2) * (randn(M,N) + 1j*randn(M,N));

X = X_clean + noise;

%% Ordinary covariance matrix
R_full = (X * X') / N;
R_full = (R_full + R_full') / 2;

%% Forward spatial smoothing
% Average COVARIANCE MATRICES, not the received signals.
R_smooth = zeros(L,L);

for k = 1:num_subarrays
    antenna_rows = k:(k + L - 1);
    X_sub = X(antenna_rows, :);

    R_sub = (X_sub * X_sub') / N;
    R_smooth = R_smooth + R_sub;
end

R_smooth = R_smooth / num_subarrays;
R_smooth = (R_smooth + R_smooth') / 2;

%% MUSIC spectra
% Both methods are given the physical path count of two.
[P_plain, eig_plain] = musicSpectrum( R_full, num_paths, scan_angles, d_over_lambda);

[P_smooth, eig_smooth] = musicSpectrum(R_smooth, num_paths, scan_angles, d_over_lambda);

%% Plot spectra
figure;

subplot(2,1,1);
plot(scan_angles, 10*log10(max(P_plain, 1e-12)), 'b', 'LineWidth', 1.5);
hold on;
xline(direct_angle, '--r', 'Direct');
xline(reflection_angle, '--k', 'Reflection');
grid on;
xlim([-90 90]);
ylim([-60 0]);
xlabel('Angle from broadside (degrees)');
ylabel('Normalized spectrum (dB)');
title('Ordinary MUSIC: coherent multipath');

subplot(2,1,2);
plot(scan_angles, 10*log10(max(P_smooth, 1e-12)),'b', 'LineWidth', 1.5);
hold on;
xline(direct_angle, '--r', 'Direct');
xline(reflection_angle, '--k', 'Reflection');
grid on;
xlim([-90 90]);
ylim([-60 0]);
xlabel('Angle from broadside (degrees)');
ylabel('Normalized spectrum (dB)');
title(sprintf('Spatially smoothed MUSIC: %d subarrays of %d antennas',  num_subarrays, L));

%% Inspect covariance eigenvalues
figure;

subplot(1,2,1);
stem(1:M, eig_plain, 'filled');
grid on;
xlabel('Eigenvalue index');
ylabel('Eigenvalue');
title('Before smoothing');

subplot(1,2,2);
stem(1:L, eig_smooth, 'filled');
grid on;
xlabel('Eigenvalue index');
ylabel('Eigenvalue');
title('After smoothing');

disp('Eigenvalues before smoothing:');
disp(eig_plain.');

disp('Eigenvalues after smoothing:');
disp(eig_smooth.');

%% Find the two strongest local peaks after smoothing
% Basic local-maximum detection; no toolbox required.
peak_indices = find( P_smooth(2:end-1) > P_smooth(1:end-2) & P_smooth(2:end-1) > P_smooth(3:end)) + 1;

[~, peak_order] = sort(P_smooth(peak_indices), 'descend');

fprintf('\nTrue arrival angles: %.1f and %.1f degrees\n', direct_angle, reflection_angle);

if numel(peak_indices) >= 2
    selected = peak_indices(peak_order(1:2));
    estimated_angles = sort(scan_angles(selected));
    true_angles = sort([direct_angle reflection_angle]);

    fprintf('Estimated angles:    %.1f and %.1f degrees\n', estimated_angles(1), estimated_angles(2));

    fprintf('Absolute errors:     %.2f and %.2f degrees\n', abs(estimated_angles(1) - true_angles(1)), abs(estimated_angles(2) - true_angles(2)));
else
    fprintf('Fewer than two local peaks were detected.\n');
end

%% Local function
function [P, eigenvalues] = musicSpectrum(R, num_paths, angles, spacing)

    array_size = size(R, 1);
    assert(num_paths < array_size, 'MUSIC requires more array elements than signal paths.');

    [V, D] = eig(R);

    [eigenvalues, order] = sort(real(diag(D)), 'descend');
    V = V(:, order);

    En = V(:, num_paths+1:end);

    m = (0:array_size-1).';
    A = exp(-1j * 2*pi * spacing * m * sind(angles));

    denominator = sum(abs(En' * A).^2, 1);
    P = 1 ./ max(denominator, 1e-12);
    P = P / max(P);
end