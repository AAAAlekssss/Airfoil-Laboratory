%% AER 303 Airfoil laboratory
set(groot, ...
    'defaultTextInterpreter', 'latex', ...
    'defaultAxesTickLabelInterpreter', 'latex', ...
    'defaultLegendInterpreter', 'latex');

%Constants
Test_length = 0.61;%m, this is the test section
test_dimension = 0.3048; %m, this is the test section width and height
pressure_rake = 0.01.*([1.67,3.33,5,6,7,8,9,10,11,12,13,14,15,16.67,18.33,20]+0.5); %in m now
chord = 100; %mm - note that the equations are not perfectly aligned
atmo_p=99550; %Pa - found from the date
water_density = 999.103; %kg/m^3 - from the temperature of 15 C
air_density = 1.202935; %kg/m^3

okabe_ito_colors = [
    0.000 0.000 0.000;  % Black
    0.902 0.624 0.000;  % Orange
    0.337 0.706 0.914;  % Sky blue
    0.000 0.620 0.451;  % Bluish green
    0.941 0.894 0.259;  % Yellow
    0.000 0.447 0.698;  % Blue
    0.835 0.369 0.000;  % Vermillion
    0.800 0.475 0.655;  % Reddish purple
    ];

%% nondimesnionalizing
tap_locations = zeros(19,2);
tap_locations(:,1) = [0,3,6,10,15,20,30,40,55,70,85,100,90,60,40,30,20,10,5];
%note that all diemsnions above are in mm, this is so that when
%nondimensionalizing it is easier
%if a Y coordinate does not have a position in the clark_Y_coordinates
%file, linear interpolation is used to find the y value
tap_locations(:,2) = [0,3.3020,4.8760,6.3000,((7.3440+7.7570)/2),8.3920,9.0680,9.1170,((8.2370+8.0350)/2),6.1430,((3.6050+3.1970)/2),0.0600,-0.4270,-1.5290,-2.2630,-2.6310,-2.9670,-2.9380,-2.6050];
tap_locations = tap_locations./chord; % now everything is in relation to the chord

%% Reading in data
f_s = 4096; %Hz, given
t_s = 30; %s, given
data_dir = fullfile(fileparts(mfilename('fullpath')), 'data'); %% making it genera for everyone to run
mat_files = dir(fullfile(data_dir, '*.mat')); %% taking out .mat files from the data folder
all_data = cell(numel(mat_files), 1); %% making an array
for file_index = 1:numel(mat_files) %% iterate
    all_data{file_index} = load(fullfile(data_dir, mat_files(file_index).name)); %% load onto the array
end

%% selectinng the 0 Hz files for later
pitot_file_index = find(strcmp({mat_files.name}, 'pitot_f=0HzP.mat'), 1);
aoa0_file_index = find(strcmp({mat_files.name}, 'aoa=0_f=0Hz.mat'), 1);
pitot_f0Hz_data = all_data{pitot_file_index};
aoa0_f0Hz_data = all_data{aoa0_file_index};

%% Pitot Tube Calculations
Manometer_P = [0,1.25,3.5,6.75,6.75,6.75,6.75,6.75,6.75,6.75,6.75,6.75,6.75,6.75,6.75,6.75,6.75,6.75,6.50,6.50,6.50,6.50,6.50,6.50,1.25,1.25,3.5,6.75; %Values , order is calibration, angles, 8deg calibration
    0,0.25,0.25,0.25,0.25,0.25,0.25,0.25,0.25,0.25,0.25,0.25,0.25,0.25,0.25,0.25,0.25,0.25,0.25,0.25,0.25,0.25,0.25,0.25,0.25,0.25,0.25,0.25]; % uncertainties
Monometer_Error = 0.5; %mmH20, given

%% Pitot P2 offset linear fit
pitot_frequencies = [0, 10, 15, 20];
pitot_filenames = {'pitot_f=0HzP.mat', 'pitot_f=10Hzp2.mat', 'pitot_f=15Hzp2.mat', 'pitot_f=20Hzp2.mat'}; % choosing the p2 ones
pitot_mean_voltage = zeros(size(pitot_frequencies)); % making a mean pitot voltage array
pitot_voltage_uncertainty = zeros(size(pitot_frequencies));  % making a uncertainty of pitot voltage array
pitot_effective_sample_size = zeros(size(pitot_frequencies)); % making a sample size of pitot voltage array

for pitot_index = 1:numel(pitot_filenames) % go through pitot files
    data_index = find(strcmp({mat_files.name}, pitot_filenames{pitot_index}), 1);
    [pitot_mean_voltage(pitot_index), pitot_voltage_uncertainty(pitot_index), pitot_effective_sample_size(pitot_index)] = mean_std_error(all_data{data_index}.v_Pitot);
    fprintf('Pitot %g Hz 95%% voltage uncertainty: %.6g V (N_eff = %.0f)\n', ...
        pitot_frequencies(pitot_index), pitot_voltage_uncertainty(pitot_index), ...
        pitot_effective_sample_size(pitot_index));
end

% Convert manometer readings from mmH2O to Pa
manometer_mmH2O = Manometer_P(1, 1:4);
manometer_to_pa = water_density * 9.81 / 1000;
manometer_pressure_pa = manometer_mmH2O * manometer_to_pa;
manometer_pressure_error_pa = repmat(Monometer_Error * manometer_to_pa, 1, size(manometer_pressure_pa, 2));

% Zero-offset calibration using the f = 0 Hz baseline
pitot_voltage_offset = pitot_mean_voltage(1);
pitot_slope = diff(manometer_pressure_pa([1,end])) / ...
    diff(pitot_mean_voltage([1,end]));

pitot_linear_fit = [pitot_slope, -pitot_slope * pitot_voltage_offset];

% Steepest and shallowest plausible calibration slopes
pitot_steep_fit = [ ...
    ((manometer_pressure_pa(end) + manometer_pressure_error_pa(end)) - ...
    (manometer_pressure_pa(1) - manometer_pressure_error_pa(1))) / ...
    ((pitot_mean_voltage(end) - pitot_voltage_uncertainty(end)) - ...
    (pitot_mean_voltage(1) + pitot_voltage_uncertainty(1))), 0];

pitot_shallow_fit = [ ...
    ((manometer_pressure_pa(end) - manometer_pressure_error_pa(end)) - ...
    (manometer_pressure_pa(1) + manometer_pressure_error_pa(1))) / ...
    ((pitot_mean_voltage(end) + pitot_voltage_uncertainty(end)) - ...
    (pitot_mean_voltage(1) - pitot_voltage_uncertainty(1))), 0];

% Adjust plausible fits to pass through the 0 Hz baseline
pitot_steep_fit(2) = -pitot_steep_fit(1) * pitot_voltage_offset;
pitot_shallow_fit(2) = -pitot_shallow_fit(1) * pitot_voltage_offset;

% Calculate slope and intercept uncertainty
pitot_slope_uncertainty = max(abs(pitot_slope - ...
    [pitot_steep_fit(1), pitot_shallow_fit(1)]));
pitot_intercept_uncertainty = 0;

% Calculate calibration and dynamic pressure
pitot_fit_voltage = linspace(pitot_voltage_offset, max(pitot_mean_voltage), 100);
pitot_fit_pressure_pa = polyval(pitot_linear_fit, pitot_fit_voltage);
pitot_dynamic_pressure_pa = polyval(pitot_linear_fit, pitot_mean_voltage);
pitot_dynamic_pressure_vector_pa = pitot_dynamic_pressure_pa(:).';

% Propagate voltage and calibration uncertainty
pitot_dynamic_pressure_uncertainty_pa = max(abs([ ...
    polyval(pitot_steep_fit, pitot_mean_voltage - pitot_voltage_uncertainty); ...
    polyval(pitot_steep_fit, pitot_mean_voltage + pitot_voltage_uncertainty); ...
    polyval(pitot_shallow_fit, pitot_mean_voltage - pitot_voltage_uncertainty); ...
    polyval(pitot_shallow_fit, pitot_mean_voltage + pitot_voltage_uncertainty)] ...
    - pitot_dynamic_pressure_pa), [], 1);

pitot_dynamic_pressure_uncertainty_vector_pa = ...
    pitot_dynamic_pressure_uncertainty_pa(:).';

% Plot calibration
figure;
colororder(okabe_ito_colors);
errorbar(pitot_mean_voltage, manometer_pressure_pa, manometer_pressure_error_pa, 'o', ...
    'Color', okabe_ito_colors(2,:), ...
    'MarkerFaceColor', okabe_ito_colors(2,:), ...
    'DisplayName', '$\mathrm{P2\ recordings\ +\ 0\ Hz\ baseline}$');
hold on;
errorbar(pitot_mean_voltage, manometer_pressure_pa, pitot_voltage_uncertainty, ...
    'horizontal', 'LineStyle', 'none', 'Color', okabe_ito_colors(2,:), ...
    'HandleVisibility', 'off');
plot(pitot_fit_voltage, pitot_fit_pressure_pa, '-', ...
    'Color', okabe_ito_colors(6,:), 'DisplayName', '$\mathrm{Linear\ fit}$');
plot(pitot_fit_voltage, polyval(pitot_steep_fit, pitot_fit_voltage), '--', ...
    'Color', okabe_ito_colors(3,:), ...
    'DisplayName', '$\mathrm{Steepest\ plausible\ fit}$');
plot(pitot_fit_voltage, polyval(pitot_shallow_fit, pitot_fit_voltage), ':', ...
    'Color', okabe_ito_colors(4,:), ...
    'DisplayName', '$\mathrm{Shallowest\ plausible\ fit}$');
xline(pitot_voltage_offset, '-', 'Color', okabe_ito_colors(1,:), ...
    'Label', '$\mathrm{0\ Hz\ baseline}$', 'HandleVisibility', 'off');
yline(0, '-', 'Color', okabe_ito_colors(6,:), 'LineWidth', 1.5, ...
    'Label', '$\mathrm{Zero\ pressure\ offset}$', 'HandleVisibility', 'off');
plot(pitot_voltage_offset, 0, 'o', ...
    'Color', okabe_ito_colors(6,:), ...
    'MarkerFaceColor', okabe_ito_colors(6,:), ...
    'HandleVisibility', 'off');
xlim([0, max(pitot_mean_voltage)]);
grid on;
xlabel('$\mathrm{Mean\ Pitot\ voltage\ (V)}$');
ylabel('$\mathrm{Manometer\ pressure\ (Pa)}$');
title('$\mathrm{Pitot\ P2\ voltage\ vs.\ manometer\ pressure}$');
legend('Location', 'northwest');

% Display calibration results
fprintf('Pitot P2 linear fit: P = %.6f * (V - %.6f)\n', ...
    pitot_slope, pitot_voltage_offset);
fprintf('Pitot P2 voltage offset: %.6f V\n', pitot_voltage_offset);
fprintf('Pitot P2 pressure at baseline: %.6f Pa\n', ...
    polyval(pitot_linear_fit, pitot_voltage_offset));
fprintf('Pitot P2 slope uncertainty: +/- %.6f Pa/V\n', pitot_slope_uncertainty);

for pitot_index = 1:numel(pitot_frequencies)
    fprintf('Pitot P2 dynamic pressure at %g Hz: %.6f +/- %.6f Pa\n', ...
        pitot_frequencies(pitot_index), pitot_dynamic_pressure_vector_pa(pitot_index), ...
        pitot_dynamic_pressure_uncertainty_vector_pa(pitot_index));
end
%% extract static port data

% Manually specify the filenames to import from the data folder.
% Include the .mat extension.
recording_filenames = {
    'aoa=0_f=0Hz.mat','aoa=0_f=20Hz.mat','aoa=1_f=20Hz.mat','aoa=2_f=20Hz.mat','aoa=3_f=20Hz.mat', ...
    'aoa=4_f=20Hz.mat','aoa=5_f=20Hz.mat','aoa=6_f=20Hz.mat','aoa=7_f=20Hz.mat','aoa=8_f=20Hz.mat', ...
    'aoa=9_f=20Hz.mat','aoa=10_f=20Hz.mat','aoa=11_f=20Hz.mat','aoa=12_f=20Hz.mat','aoa=13_f=20Hz.mat', ...
    'aoa=14_f=20Hz.mat','aoa=15_f=20Hz.mat','aoa=16_f=20Hz.mat','aoa=17_f=20Hz.mat','aoa=18_f=20Hz.mat', ...
    'aoa=19_f=20Hz.mat','aoa=20_f=20Hz.mat','aoa=8_f=10Hz.mat','aoa=8_f=10Hz2.mat','aoa=8_f=10Hz3.mat','aoa=8_f=15Hz.mat'
    };

% Specify reference recording
reference_index = 1;

% Preallocate recording storage
num_recordings = numel(recording_filenames);

if reference_index < 1 || reference_index > num_recordings || ...
        reference_index ~= floor(reference_index)
    error('Invalid reference_index.');
end

recordings = struct( ...
    'filename', cell(num_recordings,1), ...
    't', cell(num_recordings,1), ...
    'v', cell(num_recordings,1), ...
    'u_v', cell(num_recordings,1), ...
    'u_t', cell(num_recordings,1), ...
    'channel_names', cell(num_recordings,1), ...
    'is_reference', cell(num_recordings,1));

% Import each recording
for recording_index = 1:num_recordings

    % Find filename in existing MAT-file list
    data_index = find(strcmp({mat_files.name}, ...
        recording_filenames{recording_index}), 1);

    % Access previously loaded file
    loaded_data = all_data{data_index};

    % Extract time and voltage variables
    recordings(recording_index).filename = ...
        recording_filenames{recording_index};

    recordings(recording_index).t = loaded_data.t;
    recordings(recording_index).v = loaded_data.v;

    % Initialize uncertainty storage
    recordings(recording_index).u_v = ...
        NaN(height(loaded_data.v), width(loaded_data.v));

    recordings(recording_index).u_t = ...
        NaN(size(loaded_data.t));

    % Channel identities not yet established
    recordings(recording_index).channel_names = ...
        strings(1, width(loaded_data.v));

    % Identify reference recording
    recordings(recording_index).is_reference = ...
        (recording_index == reference_index);

end

% Display import summary
fprintf('Reference recording: %s\n', ...
    recordings(reference_index).filename);
fprintf('Samples per recording: %d\n', ...
    height(recordings(1).v));
%% Calculating means and stdevs
% Preallocate storage
recording_mean_voltage = cell(num_recordings,1);
recording_voltage_uncertainty = cell(num_recordings,1);
recording_effective_sample_size = cell(num_recordings,1);

% Iterate through recordings
for recording_index = 1:num_recordings

    % Number of channels in recording
    num_channels = width(recordings(recording_index).v);

    % Preallocate channel results
    recording_mean_voltage{recording_index} = zeros(1,num_channels);
    recording_voltage_uncertainty{recording_index} = zeros(1,num_channels);
    recording_effective_sample_size{recording_index} = zeros(1,num_channels);

    % Calculate mean, uncertainty and effective sample size
    for channel_index = 1:num_channels

        [recording_mean_voltage{recording_index}(channel_index), ...
            recording_voltage_uncertainty{recording_index}(channel_index), ...
            recording_effective_sample_size{recording_index}(channel_index)] = ...
            mean_std_error(recordings(recording_index).v{:,channel_index});
    end
end

low_effective_sample_size_found = false;
for recording_index = 1:num_recordings
    low_sample_channels = find( ...
        recording_effective_sample_size{recording_index} < 30);

    for channel_index = low_sample_channels
        fprintf('WARNING: Effective sample size below 30: %s, channel %d, N_eff = %.2f\n', ...
            recordings(recording_index).filename, channel_index, ...
            recording_effective_sample_size{recording_index}(channel_index));
        low_effective_sample_size_found = true;
    end
end

if ~low_effective_sample_size_found
    fprintf('All channel effective sample sizes are at least 30.\n');
end
%% Normalize all recordings against first recording

% First recording is the zero reference
normalization_reference = 1;

% Extract reference mean voltages
reference_voltage = recording_mean_voltage{normalization_reference};

% Preallocate normalized voltage storage
normalized_voltage = cell(num_recordings,1);

% Normalize all recordings
for recording_index = 1:num_recordings

    normalized_voltage{recording_index} = ...
        recording_mean_voltage{recording_index} - reference_voltage;

end

%% Static pressure sensor gain
% MPXV7002 nominal sensitivity
pressure_gain = 1000; % Pa/V - from
%https://www.mouser.com/datasheet/2/302/MPXV7002-1127332.pdf

% Calculate pressure difference for every recording and channel
pressure_difference = cell(num_recordings,1);

for recording_index = 1:num_recordings
    pressure_difference{recording_index} = ...
        pressure_gain .* normalized_voltage{recording_index};
end
fprintf('Nominal pressure gain: %.1f Pa/V\n', pressure_gain);
%% Calculate static pressure means and uncertainties
% sorage of data
static_pressure_mean = cell(num_recordings,1);
static_pressure_uncertainty = cell(num_recordings,1);
static_pressure_effective_sample_size = cell(num_recordings,1);

% Processing recordings
for recording_index = 1:num_recordings

    % Number of pressure taps
    num_taps = size(tap_locations,1);

    % Preallocate results
    static_pressure_mean{recording_index} = zeros(1,num_taps);
    static_pressure_uncertainty{recording_index} = zeros(1,num_taps);
    static_pressure_effective_sample_size{recording_index} = zeros(1,num_taps);

    % Process each pressure tap
    for tap_index = 1:num_taps

        % Extract normalized voltage time history
        voltage_samples = recordings(recording_index).v{:,tap_index};

        % Subtract the reference recording's mean voltage
        voltage_samples = voltage_samples - reference_voltage(tap_index);

        % Calculate mean voltage and 95% uncertainty
        [mean_voltage, voltage_uncertainty, n_eff] = ...
            mean_std_error(voltage_samples);

        % Convert voltage to pressure
        static_pressure_mean{recording_index}(tap_index) = pressure_gain * mean_voltage;

        % Convert voltage uncertainty to pressure uncertainty
        static_pressure_uncertainty{recording_index}(tap_index) = ...
            abs(pressure_gain) * voltage_uncertainty;

        % Store effective sample size
        static_pressure_effective_sample_size{recording_index}(tap_index) = n_eff;
    end
end

%% Calculate pressure coefficients

% Number of pressure taps
num_taps = size(tap_locations,1);

% Preallocate Cp storage
Cp = cell(num_recordings,1);

% Process each recording
for recording_index = 1:num_recordings

    % Extract fan frequency from filename
    frequency_token = regexp( ...
        recordings(recording_index).filename, ...
        'f=(\d+)Hz', 'tokens', 'once');

    fan_frequency = str2double(frequency_token{1});

    % Find corresponding Pitot dynamic pressure
    pitot_index = find(pitot_frequencies == fan_frequency, 1);

    if isempty(pitot_index)
        error('No Pitot calibration found for %g Hz.', fan_frequency);
    end

    q_inf = pitot_dynamic_pressure_vector_pa(pitot_index);

    % Calculate Cp using only the first 19 pressure taps
    Cp{recording_index} = ...
        static_pressure_mean{recording_index}(1:num_taps) ./ q_inf;
    % Identify infinite Cp values and check pressure offsets
    infinite_taps = find(isinf(Cp{recording_index}));

    for tap_index = infinite_taps

        pressure_offset = ...
            static_pressure_mean{recording_index}(tap_index);

        if abs(pressure_offset) > 1
            fprintf(['WARNING: Infinite Cp and pressure offset exceeds 1 mV: ', ...
                '%s, Tap %d, Offset = %.4f Pa\n'], ...
                recordings(recording_index).filename, ...
                tap_index, pressure_offset);
        end
    end


end
fprintf('\nPressure coefficient calculations complete.\n');

%% Wake rake velocity profiles and total drag coefficients

rake_velocities = cell(num_recordings,1);
rake_velocity_error_lower = cell(num_recordings,1);
rake_velocity_error_upper = cell(num_recordings,1);
rake_pressure_uncertainties = cell(num_recordings,1);

rake_total_drag = nan(num_recordings,1);
rake_total_drag_uncertainty = nan(num_recordings,1);
rake_total_drag_coefficient = nan(num_recordings,1);
rake_total_drag_coefficient_uncertainty = nan(num_recordings,1);

rake_available = false(num_recordings,1);
rake_start_channel = num_taps + 1;
rake_end_channel = rake_start_channel + numel(pressure_rake) - 1;
alpha_uncertainty_deg = 0.5;
rake_alpha_values = [];
rake_cd_values = [];
rake_recording_indices = [];

for recording_index = 1:num_recordings

    num_channels = width(recordings(recording_index).v);

    if num_channels < rake_end_channel
        continue;
    end

    rake_pressure_mean = zeros(1,numel(pressure_rake));
    rake_pressure_uncertainty = zeros(1,numel(pressure_rake));

    % Calculate rake pressures and their uncertainties
    for rake_index = 1:numel(pressure_rake)

        channel_index = rake_start_channel + rake_index - 1;

        voltage_samples = recordings(recording_index).v{:,channel_index};
        voltage_samples = voltage_samples - reference_voltage(channel_index);

        [mean_voltage, ~, ~] = mean_std_error(voltage_samples);

        current_voltage_uncertainty = ...
            recording_voltage_uncertainty{recording_index}(channel_index);

        reference_voltage_uncertainty = ...
            recording_voltage_uncertainty{normalization_reference}(channel_index);

        % The reference recording is exactly zero after normalization
        if recording_index == normalization_reference
            reference_voltage_uncertainty = 0;
            current_voltage_uncertainty = 0;
        end

        rake_pressure_mean(rake_index) = pressure_gain * mean_voltage;

        rake_pressure_uncertainty(rake_index) = abs(pressure_gain) * ...
            sqrt(current_voltage_uncertainty^2 + ...
            reference_voltage_uncertainty^2);

    end

    rake_available(recording_index) = true;
    rake_pressure_uncertainties{recording_index} = rake_pressure_uncertainty;

    % Find the corresponding Pitot dynamic pressure
    frequency_token = regexp(recordings(recording_index).filename, ...
        'f=(\d+)Hz', 'tokens', 'once');
    fan_frequency = str2double(frequency_token{1});

    pitot_index = find(pitot_frequencies == fan_frequency, 1);

    q_inf = pitot_dynamic_pressure_vector_pa(pitot_index);
    q_uncertainty = pitot_dynamic_pressure_uncertainty_vector_pa(pitot_index);

    U_inf = sqrt(2*q_inf/air_density);
    U_inf_uncertainty = U_inf*q_uncertainty/(2*q_inf);

    % Calculate nominal velocity and drag
    [rake_total_drag(recording_index), ...
        rake_total_drag_coefficient(recording_index), ...
        rake_u] = CalcTotalDrag( ...
        rake_pressure_mean, pressure_rake, air_density, U_inf, q_inf, ...
        0, chord/1000);

    rake_velocities{recording_index} = rake_u;

    % Velocity uncertainty, accounting for negative pressure clipping
    rake_u_lower = sqrt(2*max( ...
        rake_pressure_mean - rake_pressure_uncertainty, 0)/air_density);

    rake_u_upper = sqrt(2*max( ...
        rake_pressure_mean + rake_pressure_uncertainty, 0)/air_density);

    rake_velocity_error_lower{recording_index} = ...
        max(rake_u - rake_u_lower, 0);

    rake_velocity_error_upper{recording_index} = ...
        max(rake_u_upper - rake_u, 0);

    % Propagate rake pressure uncertainty into drag
    drag_variance = 0;
    cd_variance = 0;

    for rake_index = 1:numel(pressure_rake)

        pressure_uncertainty = rake_pressure_uncertainty(rake_index);

        if pressure_uncertainty == 0 || ~isfinite(pressure_uncertainty)
            continue;
        end

        pressure_plus = rake_pressure_mean;
        pressure_minus = rake_pressure_mean;

        pressure_plus(rake_index) = ...
            pressure_plus(rake_index) + pressure_uncertainty;

        pressure_minus(rake_index) = ...
            pressure_minus(rake_index) - pressure_uncertainty;

        [D_plus, cD_plus] = CalcTotalDrag( ...
            pressure_plus, pressure_rake, air_density, U_inf, q_inf, ...
            0, chord/1000);

        [D_minus, cD_minus] = CalcTotalDrag( ...
            pressure_minus, pressure_rake, air_density, U_inf, q_inf, ...
            0, chord/1000);

        drag_contribution = max(abs([ ...
            D_plus - rake_total_drag(recording_index), ...
            D_minus - rake_total_drag(recording_index)]));

        cd_contribution = max(abs([ ...
            cD_plus - rake_total_drag_coefficient(recording_index), ...
            cD_minus - rake_total_drag_coefficient(recording_index)]));

        drag_variance = drag_variance + drag_contribution^2;
        cd_variance = cd_variance + cd_contribution^2;

    end

    % Propagate freestream velocity uncertainty from Pitot q uncertainty
    if U_inf_uncertainty > 0 && isfinite(U_inf_uncertainty)

        U_lower = max(U_inf - U_inf_uncertainty, eps);
        U_upper = U_inf + U_inf_uncertainty;

        [D_lower, cD_lower] = CalcTotalDrag( ...
            rake_pressure_mean, pressure_rake, air_density, U_lower, q_inf, ...
            0, chord/1000);

        [D_upper, cD_upper] = CalcTotalDrag( ...
            rake_pressure_mean, pressure_rake, air_density, U_upper, q_inf, ...
            0, chord/1000);

        drag_contribution = max(abs([ ...
            D_lower - rake_total_drag(recording_index), ...
            D_upper - rake_total_drag(recording_index)]));

        cd_contribution = max(abs([ ...
            cD_lower - rake_total_drag_coefficient(recording_index), ...
            cD_upper - rake_total_drag_coefficient(recording_index)]));

        drag_variance = drag_variance + drag_contribution^2;
        cd_variance = cd_variance + cd_contribution^2;

    end

    rake_total_drag_uncertainty(recording_index) = sqrt(drag_variance);
    rake_total_drag_coefficient_uncertainty(recording_index) = sqrt(cd_variance);

end

if any(rake_available)

    fprintf('\nVelocity rake data found in %d recording(s).\n', ...
        sum(rake_available));

    % Existing profile colours from the Okabe-Ito palette
    profile_angles = [12,13,14,15,20];
    profile_colors = okabe_ito_colors([2,4,6,8,7],:);

    % Velocity profiles with horizontal error bars

    figure;
    colororder(okabe_ito_colors);
    hold on;

    for recording_index = 1:numel(rake_velocities)

        if ~rake_available(recording_index)
            continue;
        end

        aoa_token = regexp(recordings(recording_index).filename, ...
            'aoa=(-?\d+(?:\.\d+)?)', 'tokens', 'once');

        frequency_token = regexp(recordings(recording_index).filename, ...
            'f=(\d+)Hz', 'tokens', 'once');

        if isempty(aoa_token) || isempty(frequency_token)
            continue;
        end

        alpha = str2double(aoa_token{1});
        fan_frequency = str2double(frequency_token{1});
        profile_index = find(profile_angles == alpha,1);

        if fan_frequency ~= 20 || isempty(profile_index)
            continue;
        end

        if alpha == 12
            line_style = '-.';
        elseif alpha == 14
            line_style = '--';
        elseif alpha == 15
            line_style = ':';
        else
            line_style = '-';
        end

        color = profile_colors(profile_index,:);

        % Horizontal velocity uncertainty bars
        errorbar(rake_velocities{recording_index}, pressure_rake, ...
            rake_velocity_error_lower{recording_index}, ...
            rake_velocity_error_upper{recording_index}, ...
            'horizontal', 'LineStyle', 'none', ...
            'Color', color, 'HandleVisibility', 'off');

        % Velocity profile
        plot(rake_velocities{recording_index}, pressure_rake, line_style, ...
            'Color', color, 'LineWidth', 1.5, ...
            'DisplayName', sprintf('%g deg',alpha));

    end

    hold off;
    grid on;
    xlabel('$\mathrm{Velocity\ (m/s)}$');
    ylabel('$\mathrm{Rake\ height}\ y\ \mathrm{(m)}$');
    title('$\mathrm{Velocity\ rake\ profiles\ at\ 20\ Hz}$');
    legend('Location','best');

    % Total drag coefficient from rake vs angle of attack

    rake_alpha_values = [];
    rake_cd_values = [];
    rake_cd_uncertainties = [];

    for recording_index = 1:num_recordings

        if ~rake_available(recording_index)
            continue;
        end

        aoa_token = regexp(recordings(recording_index).filename, ...
            'aoa=(-?\d+(?:\.\d+)?)', 'tokens', 'once');

        frequency_token = regexp(recordings(recording_index).filename, ...
            'f=(\d+)Hz', 'tokens', 'once');

        if isempty(aoa_token) || isempty(frequency_token)
            continue;
        end

        if str2double(frequency_token{1}) == 20
            rake_recording_indices(end+1) = recording_index;
            rake_alpha_values(end+1) = str2double(aoa_token{1});
            rake_cd_values(end+1) = ...
                rake_total_drag_coefficient(recording_index);

            rake_cd_uncertainties(end+1) = ...
                rake_total_drag_coefficient_uncertainty(recording_index);

        end
    end

    [rake_alpha_values, sort_idx] = sort(rake_alpha_values);
    rake_cd_values = rake_cd_values(sort_idx);
    rake_cd_uncertainties = rake_cd_uncertainties(sort_idx);
    rake_recording_indices = rake_recording_indices(sort_idx);

    rake_total_drag_figure = figure;
    colororder(okabe_ito_colors);
    errorbar(rake_alpha_values, rake_cd_values, ...
        rake_cd_uncertainties, rake_cd_uncertainties, ...
        alpha_uncertainty_deg .* ones(size(rake_alpha_values)), ...
        alpha_uncertainty_deg .* ones(size(rake_alpha_values)), ...
        'o-', 'Color', okabe_ito_colors(6,:), ...
        'MarkerFaceColor', okabe_ito_colors(6,:), ...
        'LineWidth', 1.5, ...
        'DisplayName', '$\mathrm{Experimental\ (wake\ rake)}$');

    grid on;
    xlabel('$\alpha\ (\mathrm{deg})$');
    ylabel('$C_{D,\mathrm{total}}$');
    title('$\mathrm{Total\ drag\ coefficient\ vs.\ angle\ of\ attack}$');
    legend('Location', 'best');

else

    warning(['No velocity rake channels were found. The recordings need at least %d ', ...
        'channels (19 static taps followed by %d rake taps).'], ...
        rake_end_channel, numel(pressure_rake));

end

%% Import and nondimensionalize Clark-Y coordinates

airfoil_coordinates = readmatrix( ...
    fullfile(data_dir, 'Clark_Y_Coordinates.txt'), ...
    'NumHeaderLines', 1);

% Remove any empty or invalid rows
airfoil_coordinates = airfoil_coordinates( ...
    all(isfinite(airfoil_coordinates), 2), :);

% Nondimensionalize coordinates by chord
airfoil_x = airfoil_coordinates(:,1) ./ chord;
airfoil_y = airfoil_coordinates(:,2) ./ chord;

% Separate upper and lower surfaces
upper_mask = airfoil_y >= 0;
lower_mask = airfoil_y <= 0;

ClarkXCoordsTop = airfoil_x(upper_mask);
ClarkYCoordsTop = airfoil_y(upper_mask);

ClarkXCoordsBot = airfoil_x(lower_mask);
ClarkYCoordsBot = airfoil_y(lower_mask);

% Sort each surface in increasing x/c
[ClarkXCoordsTop, upper_order] = sort(ClarkXCoordsTop);
ClarkYCoordsTop = ClarkYCoordsTop(upper_order);

[ClarkXCoordsBot, lower_order] = sort(ClarkXCoordsBot);
ClarkYCoordsBot = ClarkYCoordsBot(lower_order);

%% Format data for Calc_cL_cD_cM

TapLocationsTopX = tap_locations(1:12,1);
TapLocationsBotX = flip(tap_locations(13:19,1)).';
% Add leading and trailing edge locations to lower taps
TapLocationsBotX = [0, TapLocationsBotX, 1];
% Store formatted data for every recording
CalcData = struct([]);

for recording_index = 1:num_recordings

    % Separate upper and lower static pressures
    PressureTop = static_pressure_mean{recording_index}(1:12);
    PressureBot = flip(static_pressure_mean{recording_index}(13:19));

    % Extrapolate lower pressure coefficients to x/c = 0 and 1
    PressureBot = [PressureTop(1), PressureBot, PressureTop(end)];

    % Find corresponding dynamic pressure
    frequency_token = regexp( ...
        recordings(recording_index).filename, ...
        'f=(\d+)Hz', 'tokens', 'once');

    fan_frequency = str2double(frequency_token{1});

    pitot_index = find(pitot_frequencies == fan_frequency, 1);
    q = pitot_dynamic_pressure_vector_pa(pitot_index);

    % Store inputs
    CalcData(recording_index).TapLocationsTopX = TapLocationsTopX;
    CalcData(recording_index).TapLocationsBotX = TapLocationsBotX;

    CalcData(recording_index).PressureTop = PressureTop;
    CalcData(recording_index).PressureBot = PressureBot;

    CalcData(recording_index).ClarkXCoordsTop = ClarkXCoordsTop;
    CalcData(recording_index).ClarkYCoordsTop = ClarkYCoordsTop;
    CalcData(recording_index).ClarkXCoordsBot = ClarkXCoordsBot;
    CalcData(recording_index).ClarkYCoordsBot = ClarkYCoordsBot;

    CalcData(recording_index).q = q;
    CalcData(recording_index).c = chord/1000;
end
%% Uncertainty Propagation
%% 1. Static pressure uncertainty

% Sensor noise uncertainty in the reference measurement
reference_uncertainty = pitot_voltage_uncertainty(1);

% Process each recording
for recording_index = 1:num_recordings

    if recording_index == normalization_reference
        static_pressure_uncertainty{recording_index} = ...
            abs(pressure_gain) * reference_uncertainty;
    else
        current_uncertainty = ...
            recording_voltage_uncertainty{recording_index}(1:num_taps);
        static_pressure_uncertainty{recording_index} = ...
            abs(pressure_gain) * sqrt( ...
            current_uncertainty.^2 + reference_uncertainty.^2);
    end
end
static_pressure_uncertainty
fprintf('Static pressure uncertainty propagation complete.\n');

%% 2. Pressure coefficient uncertainty

Cp_uncertainty = cell(num_recordings,1);

for recording_index = 1:num_recordings
    frequency_token = regexp( ...
        recordings(recording_index).filename, ...
        'f=(\d+)Hz', 'tokens', 'once');
    fan_frequency = str2double(frequency_token{1});
    pitot_index = find(pitot_frequencies == fan_frequency, 1);

    q_inf = pitot_dynamic_pressure_vector_pa(pitot_index);
    q_uncertainty = ...
        pitot_dynamic_pressure_uncertainty_vector_pa(pitot_index);

    if q_inf <= 0 || ~isfinite(q_inf) || ~isfinite(q_uncertainty)
        Cp_uncertainty{recording_index} = nan(1,num_taps);
        fprintf('WARNING: Cp uncertainty undefined for %s (q = %.4f Pa).\n', ...
            recordings(recording_index).filename, q_inf);
        continue;
    end

    pressure = static_pressure_mean{recording_index}(1:num_taps);
    pressure_uncertainty = ...
        static_pressure_uncertainty{recording_index}(1:num_taps);
    Cp_uncertainty{recording_index} = sqrt( ...
        (pressure_uncertainty ./ q_inf).^2 + ...
        (pressure .* q_uncertainty ./ q_inf^2).^2);
end
Cp_uncertainty
fprintf('Pressure coefficient uncertainty propagation complete.\n');

%% Plot Cp distributions for all angles of attack
for plot_recording = 1:num_recordings

    % Skip zero-flow reference recording
    if all(isnan(Cp{plot_recording}))
        continue;
    end

    figure;
    colororder(okabe_ito_colors);
    hold on;

    errorbar(CalcData(plot_recording).TapLocationsTopX, ...
        Cp{plot_recording}(1:12), ...
        Cp_uncertainty{plot_recording}(1:12), ...
        'o-', 'Color', okabe_ito_colors(6,:), ...
        'LineWidth', 1.5, 'MarkerFaceColor', okabe_ito_colors(6,:));

    errorbar(tap_locations(13:19,1), ...
        Cp{plot_recording}(13:19), ...
        Cp_uncertainty{plot_recording}(13:19), ...
        'o-', 'Color', okabe_ito_colors(2,:), ...
        'LineWidth', 1.5, 'MarkerFaceColor', okabe_ito_colors(2,:));

    aoa_token = regexp(recordings(plot_recording).filename, ...
        'aoa=(-?\d+(?:\.\d+)?)', 'tokens', 'once');
    frequency_token = regexp(recordings(plot_recording).filename, ...
        'f=(\d+)Hz', 'tokens', 'once');
    alpha = str2double(aoa_token{1});
    fan_frequency = str2double(frequency_token{1});

    xfoil_file = fullfile(data_dir, ...
        sprintf('cp_alfa_%g_%dHz.txt', alpha, fan_frequency));
    if ~isfile(xfoil_file)
        xfoil_file = fullfile(data_dir, sprintf('cp_alfa_%g.txt', alpha));
    end

    if isfile(xfoil_file)
        xfoil_data = readmatrix(xfoil_file, ...
            'FileType', 'text', 'NumHeaderLines', 3);
        valid_xfoil_rows = all(isfinite(xfoil_data(:,[1,3])), 2);
        if ~any(valid_xfoil_rows)
            error('XFOIL Cp file contains no valid x/Cp data: %s', xfoil_file);
        end

        plot(xfoil_data(valid_xfoil_rows,1), ...
            xfoil_data(valid_xfoil_rows,3), '--', ...
            'Color', okabe_ito_colors(1,:), ...
            'LineWidth', 1.5);
    end

    % Connect upper and lower surfaces at ends
    plot([TapLocationsTopX(1), tap_locations(19,1)], ...
        [Cp{plot_recording}(1), Cp{plot_recording}(19)], ...
        ':', 'Color', okabe_ito_colors(2,:), 'LineWidth', 1.5);
    plot([TapLocationsTopX(end), tap_locations(13,1)], ...
        [Cp{plot_recording}(12), Cp{plot_recording}(13)], ...
        ':', 'Color', okabe_ito_colors(2,:), 'LineWidth', 1.5);

    set(gca, 'YDir', 'reverse');

    xlabel('$x/c$');
    ylabel('$C_p$');

    escaped_filename = strrep( ...
        recordings(plot_recording).filename, '_', '\_');
    title(['$C_p\ \mathrm{distribution:\ ', escaped_filename, '}$']);

    if isfile(xfoil_file)
        legend('$\mathrm{Upper\ surface}$', '$\mathrm{Lower\ surface}$', ...
            '$\mathrm{XFOIL}$', ...
            'Location', 'best');
    else
        legend('$\mathrm{Upper\ surface}$', '$\mathrm{Lower\ surface}$', ...
            'Location', 'best');
    end

    grid on;
    hold off;

end

%% Combined Cp comparisons
combined_plot_groups = {
    {{'aoa=0_f=20Hz.mat'}, {'aoa=12_f=20Hz.mat'}};
    {{'aoa=14_f=20Hz.mat'}, {'aoa=16_f=20Hz.mat'}};
    {{'aoa=8_f=10Hz.mat', 'aoa=8_f=10Hz2.mat', 'aoa=8_f=10Hz3.mat'}, ...
    {'aoa=8_f=15Hz.mat'}, {'aoa=8_f=20Hz.mat'}}
    };
combined_plot_titles = {
    '$C_p\ \mathrm{comparison:\ AoA\ 0\ and\ 12\ at\ 20\ Hz}$';
    '$C_p\ \mathrm{comparison:\ AoA\ 14\ and\ 16\ at\ 20\ Hz}$';
    '$C_p\ \mathrm{comparison:\ AoA\ 8\ at\ 10,\ 15,\ and\ 20\ Hz}$'
    };
combined_series_labels = {
    {'AoA 0, 20 Hz', 'AoA 12, 20 Hz'};
    {'AoA 14, 20 Hz', 'AoA 16, 20 Hz'};
    {'AoA 8, 10 Hz (mean of 3 runs)', 'AoA 8, 15 Hz', 'AoA 8, 20 Hz'}
    };
combined_colors = okabe_ito_colors([6, 2, 4], :);

for group_index = 1:numel(combined_plot_groups)
    figure;
    hold on;
    colororder(okabe_ito_colors);

    plot_conditions = combined_plot_groups{group_index};
    plot_labels = combined_series_labels{group_index};
    for condition_index = 1:numel(plot_conditions)
        condition_filenames = plot_conditions{condition_index};
        condition_recordings = zeros(1, numel(condition_filenames));

        for filename_index = 1:numel(condition_filenames)
            recording_index = find(strcmp({recordings.filename}, ...
                condition_filenames{filename_index}), 1);
            if isempty(recording_index)
                error('Combined Cp plot recording not found: %s', ...
                    condition_filenames{filename_index});
            end
            condition_recordings(filename_index) = recording_index;
        end

        condition_cp = vertcat(Cp{condition_recordings});
        condition_uncertainty = vertcat(Cp_uncertainty{condition_recordings});
        mean_cp = mean(condition_cp, 1);
        mean_uncertainty = sqrt(sum(condition_uncertainty.^2, 1)) ./ ...
            numel(condition_recordings);
        color = combined_colors(condition_index, :);
        label = plot_labels{condition_index};

        errorbar(CalcData(condition_recordings(1)).TapLocationsTopX, ...
            mean_cp(1:12), mean_uncertainty(1:12), 'o-', ...
            'Color', color, 'MarkerFaceColor', color, ...
            'LineWidth', 1.2, 'MarkerSize', 5, ...
            'DisplayName', ['$\mathrm{', strrep(label, ' ', '\ '), ...
            '\ upper}$']);
        errorbar(tap_locations(13:19,1), ...
            mean_cp(13:19), mean_uncertainty(13:19), 's--', ...
            'Color', color, 'MarkerFaceColor', color, ...
            'LineWidth', 1.2, 'MarkerSize', 5, ...
            'DisplayName', ['$\mathrm{', strrep(label, ' ', '\ '), ...
            '\ lower}$']);
    end

    set(gca, 'YDir', 'reverse');
    xlabel('$x/c$');
    ylabel('$C_p$');
    title(combined_plot_titles{group_index});
    legend('Location', 'best');
    grid on;
    hold off;
end

%% Calculate lift, drag, and moment coefficients

for i = 1:num_recordings

    if all(isnan(Cp{i}))
        continue;
    end

    % Extract angle of attack from filename
    aoa_token = regexp(recordings(i).filename, ...
        'aoa=(-?\d+(?:\.\d+)?)', 'tokens', 'once');

    alpha = str2double(aoa_token{1});

    [cL, cD, cM] = Calc_cL_cD_cM( ...
        CalcData(i).PressureTop, ...
        CalcData(i).PressureBot, ...
        CalcData(i).q, ...
        CalcData(i).c, ...
        alpha, ...
        CalcData(i).TapLocationsTopX, ...
        CalcData(i).TapLocationsBotX, ...
        CalcData(i).ClarkXCoordsTop, ...
        CalcData(i).ClarkYCoordsTop, ...
        CalcData(i).ClarkXCoordsBot, ...
        CalcData(i).ClarkYCoordsBot);

    % Store results
    CalcData(i).cL = cL;
    CalcData(i).cD = cD;
    CalcData(i).cM = cM;

end


%% Plot Lift, Drag, and Moment Coefficients vs Angle of Attack

alpha_values = [];
cL_values = [];
cD_values = [];
cM_values = [];

for i = 2:21

    if isnan(CalcData(i).cL)
        continue;
    end

    % Extract angle of attack from filename
    aoa_token = regexp(recordings(i).filename, ...
        'aoa=(-?\d+(?:\.\d+)?)', 'tokens', 'once');

    alpha = str2double(aoa_token{1});

    alpha_values(end+1) = alpha;
    cL_values(end+1) = CalcData(i).cL;
    cD_values(end+1) = CalcData(i).cD;
    cM_values(end+1) = CalcData(i).cM;

end

% Sort by angle of attack
[alpha_values, sort_idx] = sort(alpha_values);

cL_values = cL_values(sort_idx);
cD_values = cD_values(sort_idx);
cM_values = cM_values(sort_idx);

xfoil_polar_file = fullfile(data_dir, 'polar_clark_y.txt');
xfoil_polar_data = readmatrix(xfoil_polar_file, ...
    'FileType', 'text', 'NumHeaderLines', 12);
valid_xfoil_polar_rows = all( ...
    isfinite(xfoil_polar_data(:,[1,2,3,4,5])), 2);
if ~any(valid_xfoil_polar_rows)
    error('XFOIL polar file contains no valid coefficient data: %s', ...
        xfoil_polar_file);
end
xfoil_alpha = xfoil_polar_data(valid_xfoil_polar_rows,1);
xfoil_cL = xfoil_polar_data(valid_xfoil_polar_rows,2);
xfoil_cD = xfoil_polar_data(valid_xfoil_polar_rows,3);
xfoil_cDp = xfoil_polar_data(valid_xfoil_polar_rows,4);
xfoil_cM = xfoil_polar_data(valid_xfoil_polar_rows,5);

% XFOIL reports total drag (CD) and pressure drag (CDp) separately.
xfoil_skin_friction_cd = xfoil_cD - xfoil_cDp;

figure;
errorbar(alpha_values, cD_values, ...
    zeros(size(cD_values)), zeros(size(cD_values)), ...
    alpha_uncertainty_deg .* ones(size(alpha_values)), ...
    alpha_uncertainty_deg .* ones(size(alpha_values)), 'o-', ...
    'Color', okabe_ito_colors(7,:), ...
    'MarkerFaceColor', okabe_ito_colors(7,:), 'LineWidth', 1.5, ...
    'DisplayName', '$\mathrm{Experimental\ (pressure\ taps)}$');
hold on;
plot(xfoil_alpha, xfoil_cDp, '--', ...
    'Color', okabe_ito_colors(1,:), 'LineWidth', 1.5, ...
    'DisplayName', '$\mathrm{XFOIL}\ C_{D,p}$');
hold off;
grid on;
xlabel('$\alpha\ (\mathrm{deg})$');
ylabel('$C_{D,p}$');
title('$\mathrm{Pressure\ drag\ coefficient\ vs.\ angle\ of\ attack}$');
legend('Location', 'best');

if ~isempty(rake_recording_indices)
    rake_pressure_cd_values = [CalcData(rake_recording_indices).cD];

    figure(rake_total_drag_figure);
    hold on;
    plot(xfoil_alpha, xfoil_cD, '--', ...
        'Color', okabe_ito_colors(1,:), 'LineWidth', 1.5, ...
        'DisplayName', '$\mathrm{XFOIL}$');
    hold off;
    legend('Location', 'best');
end

fprintf('\nXFOIL skin-friction drag estimate:\n');
fprintf('AoA (deg)\tC_D,total\tC_D,pressure\tC_D,friction\n');
for xfoil_index = 1:numel(xfoil_alpha)
    fprintf('%g\t\t%.6f\t%.6f\t\t%.6f\n', ...
        xfoil_alpha(xfoil_index), xfoil_cD(xfoil_index), ...
        xfoil_cDp(xfoil_index), xfoil_skin_friction_cd(xfoil_index));
end

%% Calculate Reynolds Number and Mach Number

% Atmospheric properties at 15 C
air_temperature = 15 + 273.15;       % K
air_dynamic_viscosity = 1.789e-5;    % Pa*s
gamma = 1.4;
R_air = 287.05;                      % J/(kg*K)

% Convert chord to metres
chord_m = chord / 1000;

% Calculate speed of sound
speed_of_sound = sqrt(gamma * R_air * air_temperature);

% Calculate freestream velocity
pitot_velocity = sqrt( ...
    2 .* pitot_dynamic_pressure_vector_pa ./ air_density);

% Calculate Reynolds number
Reynolds_number = ...
    (air_density .* pitot_velocity .* chord_m) ...
    ./ air_dynamic_viscosity;

% Calculate Mach number
Mach_number = pitot_velocity ./ speed_of_sound;

% Store results for each recording
for recording_index = 1:num_recordings

    frequency_token = regexp( ...
        recordings(recording_index).filename, ...
        'f=(\d+)Hz', 'tokens', 'once');

    fan_frequency = str2double(frequency_token{1});

    pitot_index = find(pitot_frequencies == fan_frequency, 1);

    recordings(recording_index).V_inf = pitot_velocity(pitot_index);
    recordings(recording_index).Re_c = Reynolds_number(pitot_index);
    recordings(recording_index).Mach = Mach_number(pitot_index);

end

% Display results
fprintf('\nFreestream Flow Properties:\n');
fprintf('Speed of sound: %.2f m/s\n\n', speed_of_sound);

fprintf('Fan Hz\tVelocity (m/s)\tReynolds Number\tMach Number\n');

for i = 1:length(pitot_frequencies)

    fprintf('%g\t%.3f\t\t%.0f\t\t%.4f\n', ...
        pitot_frequencies(i), ...
        pitot_velocity(i), ...
        Reynolds_number(i), ...
        Mach_number(i));

end
%% 3. Lift, drag, and moment coefficient uncertainty

% Preallocate pressure sensitivity storage
coefficient_sensitivity = nan(num_recordings,3,num_taps);

% Process each recording
for i = 1:num_recordings

    % Skip zero-flow reference recording
    if all(isnan(Cp{i}))
        continue;
    end

    % Extract angle of attack
    aoa_store = regexp(recordings(i).filename, ...
        'aoa=(-?\d+(?:\.\d+)?)', 'tokens', 'once');
    alpha = str2double(aoa_store{1});

    % Extract nominal pressures
    PressureTop = CalcData(i).PressureTop;
    PressureBot = CalcData(i).PressureBot;

    % Calculate sensitivity to each independent pressure measurement
    for tap_index = 1:num_taps

        PressureTop_test = PressureTop;
        PressureBot_test = PressureBot;

        % Perturb the corresponding physical pressure tap by 1 Pa
        if tap_index <= 12

            PressureTop_test(tap_index) = ...
                PressureTop_test(tap_index) + 1;

            % Account for shared leading/trailing-edge pressures
            if tap_index == 1
                PressureBot_test(1) = PressureBot_test(1) + 1;
            elseif tap_index == 12
                PressureBot_test(end) = PressureBot_test(end) + 1;
            end

        else

            PressureBot_test(tap_index - 11) = ...
                PressureBot_test(tap_index - 11) + 1;

        end

        % Recalculate coefficients with the perturbed pressure
        [cL_test, cD_test, cM_test] = Calc_cL_cD_cM( ...
            PressureTop_test, PressureBot_test, ...
            CalcData(i).q, CalcData(i).c, alpha, ...
            CalcData(i).TapLocationsTopX, ...
            CalcData(i).TapLocationsBotX, ...
            CalcData(i).ClarkXCoordsTop, ...
            CalcData(i).ClarkYCoordsTop, ...
            CalcData(i).ClarkXCoordsBot, ...
            CalcData(i).ClarkYCoordsBot);

        % Sensitivity per Pa (exact because pressure dependence is linear)
        coefficient_sensitivity(i,:,tap_index) = ...
            [cL_test - CalcData(i).cL, ...
            cD_test - CalcData(i).cD, ...
            cM_test - CalcData(i).cM];

    end

    % Extract independent voltage uncertainties
    current_voltage_uncertainty = ...
        recording_voltage_uncertainty{i}(1:num_taps);

    % Convert voltage uncertainty to pressure uncertainty
    independent_pressure_uncertainty = ...
        abs(pressure_gain) .* current_voltage_uncertainty;

    % Common reference pressure uncertainty
    reference_pressure_uncertainty = ...
        abs(pressure_gain) * pitot_voltage_uncertainty(1);

    % Find corresponding Pitot dynamic-pressure uncertainty
    frequency_token = regexp(recordings(i).filename, ...
        'f=(\d+)Hz', 'tokens', 'once');

    fan_frequency = str2double(frequency_token{1});
    pitot_index = find(pitot_frequencies == fan_frequency, 1);

    q = CalcData(i).q;
    q_uncertainty = ...
        pitot_dynamic_pressure_uncertainty_vector_pa(pitot_index);

    % Extract pressure sensitivities
    sensitivities = squeeze(coefficient_sensitivity(i,:,:));

    % Propagate pressure uncertainties, including shared reference
    pressure_variance = ...
        sum((sensitivities .* independent_pressure_uncertainty).^2, 2) + ...
        (sum(sensitivities,2) * reference_pressure_uncertainty).^2;

    % Propagate dynamic-pressure uncertainty
    coefficient_values = [CalcData(i).cL; ...
        CalcData(i).cD; ...
        CalcData(i).cM];

    q_variance = (coefficient_values ./ q .* q_uncertainty).^2;

    % Store total coefficient uncertainties
    CalcData(i).cL_uncertainty = sqrt(pressure_variance(1) + q_variance(1));
    CalcData(i).cD_uncertainty = sqrt(pressure_variance(2) + q_variance(2));
    CalcData(i).cM_uncertainty = sqrt(pressure_variance(3) + q_variance(3));

end
for i = 1:num_recordings
    fprintf('\n%s\n', recordings(i).filename);
    fprintf('cL uncertainty: %.6f\n', CalcData(i).cL_uncertainty);
    fprintf('cD uncertainty: %.6f\n', CalcData(i).cD_uncertainty);
    fprintf('cM uncertainty: %.6f\n', CalcData(i).cM_uncertainty);
end
fprintf('Lift, drag, and moment uncertainty propagation complete.\n');

if ~isempty(rake_recording_indices)
    rake_pressure_cd_uncertainties = ...
        [CalcData(rake_recording_indices).cD_uncertainty];
    valid_rake_pressure_rows = isfinite(rake_pressure_cd_values) & ...
        isfinite(rake_pressure_cd_uncertainties) & ...
        isfinite(rake_cd_uncertainties);
    rake_skin_friction_cd = ...
        rake_cd_values(valid_rake_pressure_rows) - ...
        rake_pressure_cd_values(valid_rake_pressure_rows);
    rake_skin_friction_cd_uncertainties = sqrt( ...
        rake_cd_uncertainties(valid_rake_pressure_rows).^2 + ...
        rake_pressure_cd_uncertainties(valid_rake_pressure_rows).^2);
    rake_skin_friction_alpha = ...
        rake_alpha_values(valid_rake_pressure_rows);

    figure;
    colororder(okabe_ito_colors);
    errorbar(rake_skin_friction_alpha, rake_skin_friction_cd, ...
        rake_skin_friction_cd_uncertainties, ...
        rake_skin_friction_cd_uncertainties, ...
        alpha_uncertainty_deg .* ones(size(rake_skin_friction_alpha)), ...
        alpha_uncertainty_deg .* ones(size(rake_skin_friction_alpha)), 'o-', ...
        'Color', okabe_ito_colors(6,:), ...
        'MarkerFaceColor', okabe_ito_colors(6,:), 'LineWidth', 1.5, ...
        'DisplayName', ...
        '$\mathrm{Experimental\ (wake\ rake\ total - pressure\ taps)}$');
    hold on;
    plot(xfoil_alpha, xfoil_skin_friction_cd, '--', ...
        'Color', okabe_ito_colors(1,:), 'LineWidth', 1.5, ...
        'DisplayName', '$\mathrm{XFOIL\ (}C_D-C_{D,p}\mathrm{)}$');
    hold off;
    grid on;
    xlabel('$\alpha\ (\mathrm{deg})$');
    ylabel('$C_{D,f}$');
    title('$\mathrm{Skin-friction\ drag\ coefficient\ vs.\ angle\ of\ attack}$');
    legend('Location', 'best');
end

%% 4. Reynolds number and Mach number uncertainty

% Preallocate uncertainty storage
pitot_velocity_uncertainty = nan(size(pitot_dynamic_pressure_vector_pa));
Reynolds_number_uncertainty = nan(size(pitot_dynamic_pressure_vector_pa));
Mach_number_uncertainty = nan(size(pitot_dynamic_pressure_vector_pa));

% Process each Pitot measurement
for i = 1:length(pitot_frequencies)

    q = pitot_dynamic_pressure_vector_pa(i);
    q_uncertainty = pitot_dynamic_pressure_uncertainty_vector_pa(i);

    % Skip zero or invalid dynamic pressure
    if q <= 0 || ~isfinite(q) || ~isfinite(q_uncertainty)
        continue;
    end

    % Propagate dynamic-pressure uncertainty
    pitot_velocity_uncertainty(i) = ...
        pitot_velocity(i) * q_uncertainty / (2*q);

    Reynolds_number_uncertainty(i) = ...
        Reynolds_number(i) * q_uncertainty / (2*q);

    Mach_number_uncertainty(i) = ...
        Mach_number(i) * q_uncertainty / (2*q);

end

% Store uncertainties for each recording
for recording_index = 1:num_recordings

    frequency_token = regexp( ...
        recordings(recording_index).filename, ...
        'f=(\d+)Hz', 'tokens', 'once');

    fan_frequency = str2double(frequency_token{1});
    pitot_index = find(pitot_frequencies == fan_frequency, 1);

    recordings(recording_index).V_inf_uncertainty = ...
        pitot_velocity_uncertainty(pitot_index);

    recordings(recording_index).Re_c_uncertainty = ...
        Reynolds_number_uncertainty(pitot_index);

    recordings(recording_index).Mach_uncertainty = ...
        Mach_number_uncertainty(pitot_index);

end
fprintf('\nFreestream Flow Property Uncertainties:\n');
fprintf('Fan Hz\tVelocity Uncertainty\tRe Uncertainty\tMach Uncertainty\n');

for i = 1:length(pitot_frequencies)

    fprintf('%g\t%.4f m/s\t\t%.0f\t\t%.5f\n', ...
        pitot_frequencies(i), ...
        pitot_velocity_uncertainty(i), ...
        Reynolds_number_uncertainty(i), ...
        Mach_number_uncertainty(i));

end
fprintf('Reynolds number and Mach number uncertainty propagation complete.\n');

% Match coefficient uncertainties to the plotted recordings, then sort by AoA.
cL_uncertainties = [];
cD_uncertainties = [];
cM_uncertainties = [];
for i = 2:21
    if isnan(CalcData(i).cL)
        continue;
    end

    cL_uncertainties(end+1) = CalcData(i).cL_uncertainty;
    cD_uncertainties(end+1) = CalcData(i).cD_uncertainty;
    cM_uncertainties(end+1) = CalcData(i).cM_uncertainty;
end
cL_uncertainties = cL_uncertainties(sort_idx);
cD_uncertainties = cD_uncertainties(sort_idx);
cM_uncertainties = cM_uncertainties(sort_idx);

%% Lift Coefficient
lift_fit_alpha_range = [0, 8];
lift_fit_mask = alpha_values >= lift_fit_alpha_range(1) & ...
    alpha_values <= lift_fit_alpha_range(2) & isfinite(cL_values);
if nnz(lift_fit_mask) < 2
    error('At least two finite lift data points are required in the fit range.');
end

lift_fit = polyfit(alpha_values(lift_fit_mask), cL_values(lift_fit_mask), 1);
lift_fit_values = polyval(lift_fit, alpha_values(lift_fit_mask));
lift_fit_residuals = cL_values(lift_fit_mask) - lift_fit_values;
lift_fit_r_squared = 1 - sum(lift_fit_residuals.^2) / ...
    sum((cL_values(lift_fit_mask) - mean(cL_values(lift_fit_mask))).^2);
lift_fit_line_alpha = linspace(lift_fit_alpha_range(1), ...
    lift_fit_alpha_range(2), 100);

fprintf('\nLeast-squares lift slope for AoA %.1f to %.1f deg:\n', ...
    lift_fit_alpha_range(1), lift_fit_alpha_range(2));
fprintf('dC_L/d(alpha) = %.5f per degree (%.4f per radian)\n', ...
    lift_fit(1), lift_fit(1) * 180 / pi);
fprintf('Intercept = %.5f, R^2 = %.4f, points = %d\n', ...
    lift_fit(2), lift_fit_r_squared, nnz(lift_fit_mask));

figure;
colororder(okabe_ito_colors);
errorbar(alpha_values, cL_values, ...
    cL_uncertainties, cL_uncertainties, ...
    alpha_uncertainty_deg .* ones(size(alpha_values)), ...
    alpha_uncertainty_deg .* ones(size(alpha_values)), 'o-', ...
    'Color', okabe_ito_colors(6,:), ...
    'MarkerFaceColor', okabe_ito_colors(6,:), 'LineWidth', 1.5, ...
    'DisplayName', '$\mathrm{Experimental}$');
hold on;
plot(xfoil_alpha, xfoil_cL, '--', 'Color', okabe_ito_colors(1,:), ...
    'LineWidth', 1.5, 'DisplayName', '$\mathrm{XFOIL}$');
plot(lift_fit_line_alpha, polyval(lift_fit, lift_fit_line_alpha), ':', ...
    'Color', okabe_ito_colors(2,:), 'LineWidth', 2, ...
    'DisplayName', sprintf('$\\mathrm{Least\\ squares\\ fit}\\ (%.2f^\\circ\\!:\\!%.2f^\\circ)$', ...
    lift_fit_alpha_range(1), lift_fit_alpha_range(2)));
hold off;
grid on;
xlabel('$\alpha\ (\mathrm{deg})$');
ylabel('$C_L$');
title('$C_L\ \mathrm{vs.\ angle\ of\ attack}$');
legend('Location', 'best');

%% Drag Coefficient
figure;
colororder(okabe_ito_colors);
errorbar(alpha_values, cD_values, ...
    cD_uncertainties, cD_uncertainties, ...
    alpha_uncertainty_deg .* ones(size(alpha_values)), ...
    alpha_uncertainty_deg .* ones(size(alpha_values)), 'o-', ...
    'Color', okabe_ito_colors(7,:), ...
    'MarkerFaceColor', okabe_ito_colors(7,:), 'LineWidth', 1.5, ...
    'DisplayName', '$\mathrm{Experimental}$');
hold on;
plot(xfoil_alpha, xfoil_cD, '--', 'Color', okabe_ito_colors(1,:), ...
    'LineWidth', 1.5, 'DisplayName', '$\mathrm{XFOIL}$');
hold off;
grid on;
xlabel('$\alpha\ (\mathrm{deg})$');
ylabel('$C_D$');
title('$C_D\ \mathrm{vs.\ angle\ of\ attack}$');
legend('Location', 'best');

%% Moment Coefficient
figure;
colororder(okabe_ito_colors);
errorbar(alpha_values, cM_values, ...
    cM_uncertainties, cM_uncertainties, ...
    alpha_uncertainty_deg .* ones(size(alpha_values)), ...
    alpha_uncertainty_deg .* ones(size(alpha_values)), 'o-', ...
    'Color', okabe_ito_colors(4,:), ...
    'MarkerFaceColor', okabe_ito_colors(4,:), 'LineWidth', 1.5, ...
    'DisplayName', '$\mathrm{Experimental}$');
hold on;
plot(xfoil_alpha, xfoil_cM, '--', 'Color', okabe_ito_colors(1,:), ...
    'LineWidth', 1.5, 'DisplayName', '$\mathrm{XFOIL}$');
hold off;
grid on;
xlabel('$\alpha\ (\mathrm{deg})$');
ylabel('$C_M$');
title('$C_M\ \mathrm{vs.\ angle\ of\ attack}$');
legend('Location', 'best');

%% Compare total drag from rake with pressure drag

comparison_alpha = [];
comparison_rake_cd = [];
comparison_rake_cd_uncertainty = [];
comparison_pressure_cd = [];
comparison_pressure_cd_uncertainty = [];

for recording_index = 2:21

    % Only compare recordings with valid rake and pressure data
    if ~rake_available(recording_index) || ...
            ~isfinite(CalcData(recording_index).cD) || ...
            ~isfinite(CalcData(recording_index).cD_uncertainty)
        continue;
    end

    % Extract recording conditions
    aoa_token = regexp(recordings(recording_index).filename, ...
        'aoa=(-?\d+(?:\.\d+)?)', 'tokens', 'once');

    frequency_token = regexp(recordings(recording_index).filename, ...
        'f=(\d+)Hz', 'tokens', 'once');

    if isempty(aoa_token) || isempty(frequency_token) || ...
            str2double(frequency_token{1}) ~= 20
        continue;
    end

    comparison_alpha(end+1) = str2double(aoa_token{1});

    % Total drag from wake rake
    comparison_rake_cd(end+1) = ...
        rake_total_drag_coefficient(recording_index);

    comparison_rake_cd_uncertainty(end+1) = ...
        rake_total_drag_coefficient_uncertainty(recording_index);

    % Pressure drag from surface pressure integration
    comparison_pressure_cd(end+1) = ...
        CalcData(recording_index).cD;

    comparison_pressure_cd_uncertainty(end+1) = ...
        CalcData(recording_index).cD_uncertainty;

end

% Sort all data by angle of attack
[comparison_alpha, sort_idx] = sort(comparison_alpha);

comparison_rake_cd = comparison_rake_cd(sort_idx);
comparison_rake_cd_uncertainty = ...
    comparison_rake_cd_uncertainty(sort_idx);

comparison_pressure_cd = comparison_pressure_cd(sort_idx);
comparison_pressure_cd_uncertainty = ...
    comparison_pressure_cd_uncertainty(sort_idx);

% Plot comparison
figure;
colororder(okabe_ito_colors);
hold on;

errorbar(comparison_alpha, comparison_rake_cd, ...
    comparison_rake_cd_uncertainty, comparison_rake_cd_uncertainty, ...
    alpha_uncertainty_deg .* ones(size(comparison_alpha)), ...
    alpha_uncertainty_deg .* ones(size(comparison_alpha)), 'o-', ...
    'Color', okabe_ito_colors(6,:), ...
    'MarkerFaceColor', okabe_ito_colors(6,:), ...
    'LineWidth', 1.5, ...
    'DisplayName', 'Total drag - wake rake');

errorbar(comparison_alpha, comparison_pressure_cd, ...
    comparison_pressure_cd_uncertainty, comparison_pressure_cd_uncertainty, ...
    alpha_uncertainty_deg .* ones(size(comparison_alpha)), ...
    alpha_uncertainty_deg .* ones(size(comparison_alpha)), 's-', ...
    'Color', okabe_ito_colors(7,:), ...
    'MarkerFaceColor', okabe_ito_colors(7,:), ...
    'LineWidth', 1.5, ...
    'DisplayName', 'Pressure drag - surface integration');

hold off;
grid on;
xlabel('Angle of Attack, \alpha (deg)');
ylabel('Drag Coefficient, C_D');
title('Wake Rake Total Drag vs. Surface Pressure Drag');
legend('Location', 'best');

%% AoA 8 coefficient comparisons across Reynolds numbers
aoa8_frequencies = [10, 15, 20];
aoa8_velocities = zeros(size(aoa8_frequencies));
aoa8_reynolds_numbers = zeros(size(aoa8_frequencies));
aoa8_coefficients = nan(numel(aoa8_frequencies), 3);
aoa8_coefficient_uncertainties = nan(numel(aoa8_frequencies), 3);

for speed_index = 1:numel(aoa8_frequencies)
    fan_frequency = aoa8_frequencies(speed_index);
    pitot_index = find(pitot_frequencies == fan_frequency, 1);
    aoa8_velocities(speed_index) = pitot_velocity(pitot_index);
    aoa8_reynolds_numbers(speed_index) = Reynolds_number(pitot_index);

    matching_recordings = [];
    for recording_index = 1:num_recordings
        aoa_token = regexp(recordings(recording_index).filename, ...
            'aoa=(-?\d+(?:\.\d+)?)', 'tokens', 'once');
        frequency_token = regexp(recordings(recording_index).filename, ...
            'f=(\d+)Hz', 'tokens', 'once');

        if ~isempty(aoa_token) && ~isempty(frequency_token) && ...
                str2double(aoa_token{1}) == 8 && ...
                str2double(frequency_token{1}) == fan_frequency && ...
                all(isfinite([CalcData(recording_index).cL, ...
                CalcData(recording_index).cD, CalcData(recording_index).cM]))
            matching_recordings(end+1) = recording_index;
        end
    end

    if isempty(matching_recordings)
        error('No valid AoA=8 coefficient recordings found at %g Hz.', ...
            fan_frequency);
    end

    coefficient_runs = [ ...
        [CalcData(matching_recordings).cL].', ...
        [CalcData(matching_recordings).cD].', ...
        [CalcData(matching_recordings).cM].'];
    uncertainty_runs = [ ...
        [CalcData(matching_recordings).cL_uncertainty].', ...
        [CalcData(matching_recordings).cD_uncertainty].', ...
        [CalcData(matching_recordings).cM_uncertainty].'];

    aoa8_coefficients(speed_index,:) = mean(coefficient_runs, 1);
    aoa8_coefficient_uncertainties(speed_index,:) = ...
        sqrt(sum(uncertainty_runs.^2, 1)) ./ numel(matching_recordings);
end

fprintf('\nAoA 8 coefficient summary:\n');
fprintf('Fan Hz\tVelocity (m/s)\tRe_c\tC_L\t+/-\tC_D\t+/-\tC_M\t+/-\n');
for speed_index = 1:numel(aoa8_frequencies)
    fprintf('%g\t%.3f\t\t%.0f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\n', ...
        aoa8_frequencies(speed_index), aoa8_velocities(speed_index), ...
        aoa8_reynolds_numbers(speed_index), ...
        aoa8_coefficients(speed_index,1), aoa8_coefficient_uncertainties(speed_index,1), ...
        aoa8_coefficients(speed_index,2), aoa8_coefficient_uncertainties(speed_index,2), ...
        aoa8_coefficients(speed_index,3), aoa8_coefficient_uncertainties(speed_index,3));
end

figure;
errorbar(aoa8_reynolds_numbers, aoa8_coefficients(:,1), ...
    aoa8_coefficient_uncertainties(:,1), 'o-', ...
    'Color', okabe_ito_colors(6,:), ...
    'MarkerFaceColor', okabe_ito_colors(6,:), 'LineWidth', 1.5);
grid on;
xlabel('$Re_c$');
ylabel('$C_L$');
title('$C_L\ \mathrm{at}\ \alpha=8^\circ$');

figure;
errorbar(aoa8_reynolds_numbers, aoa8_coefficients(:,2), ...
    aoa8_coefficient_uncertainties(:,2), 'o-', ...
    'Color', okabe_ito_colors(7,:), ...
    'MarkerFaceColor', okabe_ito_colors(7,:), 'LineWidth', 1.5);
grid on;
xlabel('$Re_c$');
ylabel('$C_D$');
title('$C_D\ \mathrm{at}\ \alpha=8^\circ$');

figure;
errorbar(aoa8_reynolds_numbers, aoa8_coefficients(:,3), ...
    aoa8_coefficient_uncertainties(:,3), 'o-', ...
    'Color', okabe_ito_colors(4,:), ...
    'MarkerFaceColor', okabe_ito_colors(4,:), 'LineWidth', 1.5);
grid on;
xlabel('$Re_c$');
ylabel('$C_M$');
title('$C_M\ \mathrm{at}\ \alpha=8^\circ$');
%% Drag Polar: Cd vs Cl, with uncertainties

figure;
colororder(okabe_ito_colors);
hold on;

% Experimental data with horizontal and vertical uncertainty
errorbar(cL_values, cD_values, ...
    cD_uncertainties, cD_uncertainties, ...
    cL_uncertainties, cL_uncertainties, ...
    'o-', ...
    'Color', okabe_ito_colors(6,:), ...
    'MarkerFaceColor', okabe_ito_colors(6,:), ...
    'LineWidth', 1.5, ...
    'DisplayName', 'Experimental');

% XFOIL prediction
plot(xfoil_cL, xfoil_cD, '--', ...
    'Color', okabe_ito_colors(7,:), ...
    'LineWidth', 1.5, ...
    'DisplayName', 'XFOIL');

xlabel('Lift Coefficient, C_L');
ylabel('Drag Coefficient, C_D');
title('Drag Polar: C_D vs. C_L');
legend('Location', 'best');
grid on;
hold off;
%% Drag Polar: Cd vs Cl, with uncertainties

figure;
colororder(okabe_ito_colors);
hold on;

% Experimental data with horizontal and vertical uncertainty
errorbar(cL_values, cD_values, ...
    cD_uncertainties, cD_uncertainties, ...
    cL_uncertainties, cL_uncertainties, ...
    'o-', ...
    'Color', okabe_ito_colors(6,:), ...
    'MarkerFaceColor', okabe_ito_colors(6,:), ...
    'LineWidth', 1.5, ...
    'DisplayName', 'Experimental');

% XFOIL prediction
plot(xfoil_cL, xfoil_cD, '--', ...
    'Color', okabe_ito_colors(7,:), ...
    'LineWidth', 1.5, ...
    'DisplayName', 'XFOIL');

xlabel('Lift Coefficient, C_L');
ylabel('Drag Coefficient, C_D');
title('Drag Polar: C_D vs. C_L');
legend('Location', 'best');
grid on;
hold off;
