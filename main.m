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
    [pitot_mean_voltage(pitot_index), pitot_voltage_uncertainty(pitot_index), ...
        pitot_effective_sample_size(pitot_index)] = ...
        mean_std_error(all_data{data_index}.v_Pitot);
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
pitot_fit_voltage = linspace(min(pitot_mean_voltage), max(pitot_mean_voltage), 100);
pitot_fit_pressure_pa = polyval(pitot_linear_fit, pitot_fit_voltage); % fitting the best fit line through the error bars

pitot_steep_voltage = [pitot_mean_voltage(1) + pitot_voltage_uncertainty(1), pitot_mean_voltage(end) - pitot_voltage_uncertainty(end)];
pitot_steep_pressure = [manometer_pressure_pa(1) - manometer_pressure_error_pa(1), manometer_pressure_pa(end) + manometer_pressure_error_pa(end)];
pitot_steep_fit = polyfit(pitot_steep_voltage, pitot_steep_pressure, 1); % fitting the steepest plausible line through the error bars

pitot_shallow_voltage = [pitot_mean_voltage(1) - pitot_voltage_uncertainty(1), pitot_mean_voltage(end) + pitot_voltage_uncertainty(end)];
pitot_shallow_pressure = [manometer_pressure_pa(1) + manometer_pressure_error_pa(1), manometer_pressure_pa(end) - manometer_pressure_error_pa(end)];
pitot_shallow_fit = polyfit(pitot_shallow_voltage, pitot_shallow_pressure, 1); % fitting the shallowest plausible line through the error bars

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
grid on;
xlabel('Mean Pitot voltage (V)');
ylabel('Manometer pressure (Pa)');
title('Pitot P2 voltage vs. manometer pressure');
legend('Location', 'northwest');

fprintf('Pitot P2 linear fit: P = %.6f * V %+.6f Pa\n', ...
    pitot_linear_fit(1), pitot_linear_fit(2));
fprintf('Pitot P2 fit offset: %.6f Pa\n', pitot_linear_fit(2));

%% autocorrelation function and effective sample size calculation

function [mean_value, error_95, n_eff] = mean_std_error(samples)
samples = samples(:);
centered_samples = samples - mean(samples);
variance_sum = sum(centered_samples .^ 2);

num_lags = min(20, numel(samples) - 1);
acf_sum = 0;
for lag = 1:num_lags
    acf_sum = acf_sum + ...
        sum(centered_samples(1:end-lag) .* centered_samples(1+lag:end)) ...
        / variance_sum;
end
n_eff_d = 1 + 2 * acf_sum;

n_eff = numel(samples) / n_eff_d;
mean_value = mean(samples);
error_95 = 1.96 * std(samples) / sqrt(n_eff);
end
