clear; clc; close all;
rng(3);

%% Simulation parameters
M = 8;
N = 10;
d_over_lambda = 0.5;
SNR_dB = -10;

num_paths = 2;
num_subarrays = 2;

reflection_amplitude = 1.5;
wavelength = 0.125;          % Approximate wavelength at 2.4 GHz

scan_angles = -90:0.1:90;

room_width = 12;            % Meters
room_height = 8;

grid_step = 0.10;           % Initial 10 cm search grid
fine_step = 0.01;           % Local 1 cm refinement

num_clients = 41;
ap_counts = 3:6;

%% Access-point geometry
% Six APs around the room boundary.
ap_positions = [
     0,  1;
     0,  7;
     6,  8;
    12,  7;
    12,  1;
     6,  0
];

num_APs = size(ap_positions, 1);
room_center = [room_width/2, room_height/2];

% Point each array's broadside toward the room center.
toward_center = room_center - ap_positions;
broadside_deg = atan2d(toward_center(:,2), toward_center(:,1));

% Unit vectors along the antenna rows.
array_axes = [-sind(broadside_deg), cosd(broadside_deg)];

% One reflecting wall per AP:
% 1 = left, 2 = right, 3 = bottom, 4 = top.
% Select walls away from the AP to avoid degenerate reflections.
reflection_walls = [2 2 3 1 1 4];

%% Fixed, reproducible client locations
% Keep clients at least 1 m from room boundaries.
client_positions = [1 + (room_width-2)*rand(num_clients,1), 1 + (room_height-2)*rand(num_clients,1)];

% Give the first example a convenient known position.
client_positions(1,:) = [4.35, 3.25];

%% Search grid
[x_grid, y_grid] = meshgrid( 0:grid_step:room_width, 0:grid_step:room_height);

grid_points = [x_grid(:), y_grid(:)];

%% All AP combinations
combinations = cell(size(ap_counts));
errors = cell(size(ap_counts));

for c = 1:numel(ap_counts)
    combinations{c} = nchoosek(1:num_APs, ap_counts(c));
    errors{c} = zeros(num_clients, size(combinations{c},1));
end

example_log_map = [];
example_estimate = [];

%% Main experiment
for client_idx = 1:num_clients

    true_position = client_positions(client_idx,:);

    % Each column contains the MUSIC spectrum for one AP.
    spectra = zeros(numel(scan_angles), num_APs);

    for ap_idx = 1:num_APs

        ap = ap_positions(ap_idx,:);
        axis_vector = array_axes(ap_idx,:);

        %% Direct-path geometry
        direct_angle = bearingAngle(true_position, ap, axis_vector);
        direct_distance = norm(true_position - ap);

        %% Reflected-path geometry using a virtual source
        image_position = true_position;

        switch reflection_walls(ap_idx)
            case 1
                image_position(1) = -true_position(1);
            case 2
                image_position(1) = 2*room_width - true_position(1);
            case 3
                image_position(2) = -true_position(2);
            case 4
                image_position(2) = 2*room_height - true_position(2);
        end

        reflected_angle = bearingAngle(image_position, ap, axis_vector);
        reflected_distance = norm(image_position - ap);

        % Relative propagation phase, plus a wall phase reversal.
        phase_difference = -2*pi * (reflected_distance-direct_distance)/wavelength + pi;

        alpha = reflection_amplitude * exp(1j*phase_difference);

        %% Generate coherent received signals
        m = (0:M-1).';

        a_direct = exp(-1j*2*pi*d_over_lambda * m*sind(direct_angle));

        a_reflected = exp(-1j*2*pi*d_over_lambda  * m*sind(reflected_angle));

        s = exp(1j*(pi/4 + (pi/2)*randi([0 3],1,N)));

        X_clean = (a_direct + alpha*a_reflected)*s;

        % Equal direct-path SNR at all APs for this baseline.
        noise_power = 10^(-SNR_dB/10);

        noise = sqrt(noise_power/2) * (randn(M,N) + 1j*randn(M,N));

        X = X_clean + noise;

        %% Spatial smoothing and MUSIC
        spectra(:,ap_idx) = smoothedMusic( X, num_subarrays, num_paths, scan_angles, d_over_lambda);
    end

    %% Evaluate each AP's spectrum across the entire room
    log_scores = locationScores( grid_points, ap_positions, array_axes, scan_angles, spectra);

    %% Evaluate every subset using the SAME received data
    for c = 1:numel(ap_counts)

        subsets = combinations{c};

        for subset_idx = 1:size(subsets,1)

            selected_APs = subsets(subset_idx,:);

            combined_score = sum(log_scores(:,selected_APs), 2);

            [~, best_idx] = max(combined_score);
            coarse_position = grid_points(best_idx,:);

            %% Refine around the strongest coarse-grid point
            fine_x = max(0, coarse_position(1)-grid_step):fine_step: min(room_width, coarse_position(1)+grid_step);

            fine_y = max(0, coarse_position(2)-grid_step):fine_step: min(room_height, coarse_position(2)+grid_step);

            [fx, fy] = meshgrid(fine_x, fine_y);
            fine_points = [fx(:), fy(:)];

            fine_scores = locationScores( ...
                fine_points, ap_positions(selected_APs,:), ...
                array_axes(selected_APs,:), scan_angles, ...
                spectra(:,selected_APs));

            [~, fine_idx] = max(sum(fine_scores,2));
            estimated_position = fine_points(fine_idx,:);

            errors{c}(client_idx,subset_idx) = ...
                norm(estimated_position - true_position);

            % Save the first client's six-AP result for plotting.
            if client_idx == 1 && ap_counts(c) == 6
                example_log_map = reshape(combined_score, size(x_grid));
                example_estimate = estimated_position;
            end
        end
    end

    fprintf('Finished client %d of %d\n', client_idx, num_clients);
end

%% Summary statistics
mean_error = zeros(numel(ap_counts),1);
median_error = zeros(numel(ap_counts),1);
p90_error = zeros(numel(ap_counts),1);
estimate_count = zeros(numel(ap_counts),1);

for c = 1:numel(ap_counts)
    e = sort(errors{c}(:));

    estimate_count(c) = numel(e);
    mean_error(c) = mean(e);
    median_error(c) = median(e);

    % Nearest-rank empirical 90th percentile.
    p90_error(c) = e(ceil(0.90*numel(e)));
end

results = table( ...
    ap_counts.', estimate_count, mean_error, median_error, p90_error, ...
    'VariableNames', ...
    {'AP_Count','Estimates','Mean_m','Median_m','P90_m'});

disp(results);

%% Localization-error CDFs
figure;
hold on;

for c = 1:numel(ap_counts)
    e = sort(errors{c}(:));
    cumulative_probability = (1:numel(e)).'/numel(e);

    stairs([0; e], [0; cumulative_probability], ...
        'LineWidth', 1.5);
end

grid on;
xlabel('Localization error (m)');
ylabel('Cumulative probability');
title(sprintf('Localization error across AP combinations: SNR = %g dB', ...
    SNR_dB));
legend('3 APs','4 APs','5 APs','6 APs', 'Location','southeast');
ylim([0 1]);

%% Example six-AP location heatmap
% Convert natural-log scores to dB relative to the maximum.
relative_dB = (10/log(10)) ...
    * (example_log_map - max(example_log_map(:)));

figure;
imagesc(x_grid(1,:), y_grid(:,1), relative_dB);
set(gca, 'YDir','normal');
axis equal tight;
caxis([-60 0]);
colorbar;
hold on;

h_ap = plot(ap_positions(:,1), ap_positions(:,2), ...
    'wv', 'MarkerFaceColor','k', 'MarkerSize',9);

h_true = plot(client_positions(1,1), client_positions(1,2), ...
    'go', 'MarkerSize',10, 'LineWidth',2);

h_est = plot(example_estimate(1), example_estimate(2), ...
    'rx', 'MarkerSize',12, 'LineWidth',2);

xlabel('x position (m)');
ylabel('y position (m)');
title('Six-AP location score relative to maximum (dB)');
legend([h_ap h_true h_est], ...
    {'Access points','True position','Estimated position'}, ...
    'Location','best');

fprintf('\nExample true position:      (%.2f, %.2f) m\n', ...
    client_positions(1,1), client_positions(1,2));

fprintf('Example estimated position: (%.2f, %.2f) m\n', ...
    example_estimate(1), example_estimate(2));

%% Local functions

function theta = bearingAngle(points, ap, array_axis)
    displacement = points - ap;
    distance = sqrt(sum(displacement.^2,2));

    % Projection onto the antenna-row direction equals sin(theta).
    u = (displacement * array_axis.') ./ max(distance, 1e-12);
    u = max(-1, min(1, u));

    theta = asind(u);
end

function P = smoothedMusic(X, groups, paths, angles, spacing)
    [M, N] = size(X);
    L = M - groups + 1;

    assert(L > paths, 'Subarray must contain more elements than paths.');

    R = zeros(L,L);

    for k = 1:groups
        X_sub = X(k:k+L-1,:);
        R = R + (X_sub*X_sub')/N;
    end

    R = R/groups;
    R = (R + R')/2;

    [V,D] = eig(R);
    [~,order] = sort(real(diag(D)), 'descend');
    V = V(:,order);

    En = V(:,paths+1:end);

    m = (0:L-1).';
    A = exp(-1j*2*pi*spacing*m*sind(angles));

    denominator = sum(abs(En'*A).^2,1);
    P = 1 ./ max(denominator,1e-12);
    P = (P/max(P)).';
end

function scores = locationScores(points, aps, axes, angles, spectra)
    num_APs = size(aps,1);
    scores = zeros(size(points,1), num_APs);

    for k = 1:num_APs
        theta = bearingAngle(points, aps(k,:), axes(k,:));

        spectrum_values = interp1( ...
            angles(:), spectra(:,k), theta, 'linear');

        scores(:,k) = log(max(spectrum_values,1e-12));

        % Bearing is undefined exactly at an AP.
        distance = sqrt(sum((points-aps(k,:)).^2,2));
        scores(distance < 1e-9,k) = -Inf;
    end
end