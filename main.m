%% AER 303 Airfoil laboratory
%Constants
Test_length = 0.61;%m, this is the test section
test_dimension = 0.3048; %m, this is the test section width and height
pressure_rake = 0.01.*([1.67,3.33,5,6,7,8,9,10,11,12,13,14,15,16.67,18.33,20]+0.5); %in m now
chord = 100; %mm - note that the equations are not perfectly aligned
atmo_p=99550; %Pa - found from the date
water_density = 999.103; %kg/m^3 - from the temperature of 15 C
air_density = 1.202935; %kg/m^3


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
project_dir = fileparts(mfilename('fullpath'));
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

manometer_mmH2O = Manometer_P(1, 1:4);
manometer_to_pa = water_density * 9.81 / 1000;
manometer_pressure_pa = manometer_mmH2O * manometer_to_pa;
manometer_pressure_error_pa = repmat(Monometer_Error * manometer_to_pa, ...
    1, size(manometer_pressure_pa, 2));

pitot_linear_fit = polyfit(pitot_mean_voltage, manometer_pressure_pa, 1);
pitot_fit_voltage = linspace(0, max(pitot_mean_voltage), 100);
pitot_fit_pressure_pa = polyval(pitot_linear_fit, pitot_fit_voltage); % fitting the best fit line through the error bars

pitot_steep_voltage = [pitot_mean_voltage(1) + pitot_voltage_uncertainty(1), pitot_mean_voltage(end) - pitot_voltage_uncertainty(end)];
pitot_steep_pressure = [manometer_pressure_pa(1) - manometer_pressure_error_pa(1), manometer_pressure_pa(end) + manometer_pressure_error_pa(end)];
pitot_steep_fit = polyfit(pitot_steep_voltage, pitot_steep_pressure, 1); % fitting the steepest plausible line through the error bars

pitot_shallow_voltage = [pitot_mean_voltage(1) - pitot_voltage_uncertainty(1), pitot_mean_voltage(end) + pitot_voltage_uncertainty(end)];
pitot_shallow_pressure = [manometer_pressure_pa(1) + manometer_pressure_error_pa(1), manometer_pressure_pa(end) - manometer_pressure_error_pa(end)];
pitot_shallow_fit = polyfit(pitot_shallow_voltage, pitot_shallow_pressure, 1); % fitting the shallowest plausible line through the error bars
pitot_intercept_uncertainty = max(abs(pitot_linear_fit(2) - pitot_steep_fit(2)), ...
    abs(pitot_linear_fit(2) - pitot_shallow_fit(2))); % largest plausible deviation from the best-fit intercept
pitot_slope_uncertainty = max(abs(pitot_linear_fit(1) - pitot_steep_fit(1)), ...
    abs(pitot_linear_fit(1) - pitot_shallow_fit(1)));

% Convert the mean P2 voltages to dynamic pressure using the calibration line.
pitot_dynamic_pressure_pa = polyval(pitot_linear_fit, pitot_mean_voltage);
pitot_dynamic_pressure_vector_pa = pitot_dynamic_pressure_pa(:).';

% Include uncertainty in both the voltage reading and the plausible fit lines.
pitot_dynamic_pressure_uncertainty_pa = zeros(size(pitot_mean_voltage));
for pitot_index = 1:numel(pitot_mean_voltage)
    nominal_pressure = pitot_dynamic_pressure_pa(pitot_index);

    plausible_pressures = [
        polyval(pitot_steep_fit, pitot_mean_voltage(pitot_index) - pitot_voltage_uncertainty(pitot_index)), ...
        polyval(pitot_steep_fit, pitot_mean_voltage(pitot_index) + pitot_voltage_uncertainty(pitot_index)), ...
        polyval(pitot_shallow_fit, pitot_mean_voltage(pitot_index) - pitot_voltage_uncertainty(pitot_index)), ...
        polyval(pitot_shallow_fit, pitot_mean_voltage(pitot_index) + pitot_voltage_uncertainty(pitot_index))
        ];
    pitot_dynamic_pressure_uncertainty_pa(pitot_index) = ...
        max(abs(plausible_pressures - nominal_pressure));
end
pitot_dynamic_pressure_uncertainty_vector_pa = ...
    pitot_dynamic_pressure_uncertainty_pa(:).';

figure;
errorbar(pitot_mean_voltage, manometer_pressure_pa, manometer_pressure_error_pa, 'o', ...
    'DisplayName', 'P2 recordings + 0 Hz baseline');
hold on;
errorbar(pitot_mean_voltage, manometer_pressure_pa, pitot_voltage_uncertainty, ...
    'horizontal', 'LineStyle', 'none', 'HandleVisibility', 'off');
plot(pitot_fit_voltage, pitot_fit_pressure_pa, '-', 'DisplayName', 'Linear fit');
plot(pitot_fit_voltage, polyval(pitot_steep_fit, pitot_fit_voltage), '--', ...
    'DisplayName', 'Steepest plausible fit');
plot(pitot_fit_voltage, polyval(pitot_shallow_fit, pitot_fit_voltage), ':', ...
    'DisplayName', 'Shallowest plausible fit');
xline(0, 'k-', 'V = 0', 'HandleVisibility', 'off');
yline(pitot_linear_fit(2), 'b-', 'Best-fit y-intercept', 'HandleVisibility', 'off');
yline(pitot_steep_fit(2), 'r--', 'Steep-fit y-intercept', 'HandleVisibility', 'off');
yline(pitot_shallow_fit(2), 'm:', 'Shallow-fit y-intercept', 'HandleVisibility', 'off');
plot(0, pitot_linear_fit(2), 'bo', 'MarkerFaceColor', 'b', ...
    'HandleVisibility', 'off');
xlim([0, max(pitot_mean_voltage)]);
grid on;
xlabel('Mean Pitot voltage (V)');
ylabel('Manometer pressure (Pa)');
title('Pitot P2 voltage vs. manometer pressure');
legend('Location', 'northwest');

fprintf('Pitot P2 linear fit: P = %.6f * V %+.6f Pa\n', ...
    pitot_linear_fit(1), pitot_linear_fit(2));
fprintf('Pitot P2 y-intercept: %.6f Pa +/- %.6f Pa\n', ...
    pitot_linear_fit(2), pitot_intercept_uncertainty);
fprintf('Pitot P2 plausible y-intercept range: %.6f to %.6f Pa\n', ...
    min(pitot_steep_fit(2), pitot_shallow_fit(2)), ...
    max(pitot_steep_fit(2), pitot_shallow_fit(2)));
fprintf('Pitot P2 slope uncertainty: +/- %.6f Pa/V\n', pitot_slope_uncertainty);
for pitot_index = 1:numel(pitot_frequencies)
    fprintf('Pitot P2 dynamic pressure at %g Hz: %.6f +/- %.6f Pa\n', ...
        pitot_frequencies(pitot_index), pitot_dynamic_pressure_vector_pa(pitot_index), ...
        pitot_dynamic_pressure_uncertainty_vector_pa(pitot_index));
end


%% autocorrelation function and effective sample size calculation

function [mean_value, error_95, n_eff] = mean_std_error(samples)
samples = samples(:);
valid_samples = samples(~isnan(samples));
num_valid = numel(valid_samples);

if num_valid == 0
    mean_value = NaN;
    error_95 = NaN;
    n_eff = NaN;
    return;
end

mean_value = mean(valid_samples);
centered_samples = samples - mean_value;
valid_mask = ~isnan(samples);
variance_sum = sum(centered_samples(valid_mask) .^ 2);

if variance_sum == 0
    n_eff = num_valid;
    error_95 = 0;
    return;
end

num_lags = min(20, numel(samples) - 1);
acf_sum = 0;
for lag = 1:num_lags
    lagged_valid = valid_mask(1:end-lag) & valid_mask(1+lag:end);
    lagged_samples = centered_samples(1:end-lag);
    lead_samples = centered_samples(1+lag:end);
    num_valid_pairs = nnz(lagged_valid);
    if num_valid_pairs > 0
        acf_sum = acf_sum + ...
            sum(lagged_samples(lagged_valid) .* lead_samples(lagged_valid)) ...
            / variance_sum * (numel(lagged_valid) / num_valid_pairs);
    end
end
n_eff_d = 1 + 2 * acf_sum;

n_eff = min(num_valid, max(1, num_valid / n_eff_d));
error_95 = 1.96 * std(valid_samples) / sqrt(n_eff);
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
fprintf('\nTimetable data import complete.\n');
fprintf('Number of recordings imported: %d\n', num_recordings);
fprintf('Reference recording: %s\n', ...
    recordings(reference_index).filename);
fprintf('Measurements per recording: %d channels\n', ...
    width(recordings(1).v));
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

    fprintf('Processed recording: %s\n', ...
        recordings(recording_index).filename);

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

    % Exclude zero-speed reference
    if q_inf == 0
        Cp{recording_index} = NaN(1,num_taps);
        continue;
    end

    % Calculate Cp using only the first 19 pressure taps
    Cp{recording_index} = ...
        static_pressure_mean{recording_index}(1:num_taps) ./ q_inf

end

fprintf('\nPressure coefficient calculations complete.\n');

%% Import and nondimensionalize Clark-Y coordinates

airfoil_coordinates = readmatrix( ...
    fullfile(project_dir, 'Clark_Y_Coordinates.txt'), ...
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
TapLocationsBotX = tap_locations(13:19,1).';
% Add leading and trailing edge locations to lower taps
TapLocationsBotX = [0, TapLocationsBotX, 1];
% Store formatted data for every recording
CalcData = struct([]);

for recording_index = 1:num_recordings

    % Separate upper and lower pressure coefficients
    PressureTop = Cp{recording_index}(1:12);
    PressureBot = Cp{recording_index}(13:19);

    % Extrapolate lower pressure coefficients to x/c = 0 and 1
    PressureBot = interp1( ...
        tap_locations(13:19,1), PressureBot, ...
        TapLocationsBotX, 'linear', 'extrap');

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
%% Plot Cp distributions for all angles of attack

for plot_recording = 1:num_recordings

    % Skip zero-flow reference recording
    if all(isnan(Cp{plot_recording}))
        continue;
    end

    figure;
    hold on;

    plot(CalcData(plot_recording).TapLocationsTopX, ...
        Cp{plot_recording}(1:12), ...
        'bo-', 'LineWidth', 1.5, 'MarkerFaceColor', 'b');

    lower_x = CalcData(plot_recording).TapLocationsBotX;
    lower_cp = CalcData(plot_recording).PressureBot;
    [lower_x, lower_order] = sort(lower_x);
    lower_cp = lower_cp(lower_order);
    lower_x_plot = linspace(0, 1, 400);
    lower_cp_plot = interp1(lower_x, lower_cp, lower_x_plot, 'linear');

    plot(lower_x_plot, lower_cp_plot, 'r-', 'LineWidth', 1.5);
    plot(tap_locations(13:19,1), Cp{plot_recording}(13:19), ...
        'ro', 'MarkerFaceColor', 'r');

    set(gca, 'YDir', 'reverse');

    xlabel('x/c');
    ylabel('C_p');

    title(['Pressure Coefficient Distribution: ', ...
        recordings(plot_recording).filename]);

    legend('Upper surface', 'Lower surface', ...
        'Location', 'best');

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
%% Calculate Reynolds Number

% Dynamic viscosity of air
air_dynamic_viscosity = 1.81e-5; % Pa*s (approximately 20 C)

% Convert chord to metres
chord_m = chord / 1000;

% Calculate freestream velocity for each fan frequency
pitot_velocity = sqrt( ...
    2 .* pitot_dynamic_pressure_vector_pa ./ air_density);

% Calculate Reynolds number for each fan frequency
Reynolds_number = ...
    (air_density .* pitot_velocity .* chord_m) ...
    ./ air_dynamic_viscosity;

% Store results for each recording
for recording_index = 1:num_recordings

    frequency_token = regexp( ...
        recordings(recording_index).filename, ...
        'f=(\d+)Hz', 'tokens', 'once');

    fan_frequency = str2double(frequency_token{1});

    pitot_index = find(pitot_frequencies == fan_frequency, 1);

    recordings(recording_index).V_inf = pitot_velocity(pitot_index);

    recordings(recording_index).Re_c = Reynolds_number(pitot_index);

end

% Display Reynolds numbers
fprintf('\nReynolds Numbers:\n');

for i = 1:length(pitot_frequencies)
    fprintf('Fan frequency %g Hz: V = %.3f m/s, Re_c = %.0f\n', ...
        pitot_frequencies(i), ...
        pitot_velocity(i), ...
        Reynolds_number(i));
end
