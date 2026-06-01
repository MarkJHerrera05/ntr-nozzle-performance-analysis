% Nuclear Thermal Rocket Nozzle Performance Analysis
%
% This script analyzes a simplified nuclear thermal rocket propulsion model.
% It computes:
%   1. Specific impulse ratio vs. downstream Mach number M2
%   2. Nondimensional thrust ratio vs. downstream Mach number M2
%   3. Performance trends vs. friction parameter fL/D
%   4. Design-point inlet area and mass flow rate for a required thrust
%
% Assumptions:
%   - Hydrogen propellant
%   - Constant gamma
%   - Vacuum nozzle operation
%   - One-dimensional compressible flow
%   - Small upstream Mach number approximation

clc;
clear;
close all;

%% ---------------- USER OPTIONS ----------------

SAVE_FIGURES = true;          % Set true to save plots for GitHub
FIGURE_FOLDER = "figures";     % Folder where plots are saved if enabled

%% ---------------- GIVEN VALUES ----------------

gamma = 1.3;                   % Specific heat ratio
R_H2 = 8314 / 2;               % J/(kg*K), gas constant for hydrogen

Tw_max = 2800;                 % K, maximum wall temperature
T01 = 70;                      % K, inlet stagnation temperature
p01 = 1e6;                     % Pa, inlet stagnation pressure

thrust_required = 100000;      % N, required thrust

fLD_values = [2, 4];           % fL/D values for Part (b)
M2_grid = linspace(0.2, 1.0, 400);

Ae_At = 15;                    % Nozzle expansion ratio
fLD_design = 2;                % Design-point fL/D value

%% ---------------- NOZZLE RELATIONS ----------------

% Isentropic area-Mach relation:
% A/A* = (1/M) * [ 2/(gamma+1) * (1 + ((gamma-1)/2)M^2) ]^((gamma+1)/(2(gamma-1)))
area_mach = @(M) isentropic_area_mach(M, gamma);

% Solve for exit Mach number using Ae/At
Me = fzero(@(M) area_mach(M) - Ae_At, 3);

% Exit pressure ratio: pe/p02
pe_p02 = static_to_stagnation_pressure_ratio(Me, gamma);

% Common nondimensional nozzle contribution used in thrust ratio
nozzle_factor_thrust = (1 + 1/(gamma * Me^2)) * ...
    sqrt((2 / (gamma - 1)) * (1 - pe_p02^((gamma - 1) / gamma)));

% Common velocity factor used in equivalent exhaust velocity
% u_eq = nozzle_factor_velocity * sqrt(T02)
nozzle_factor_velocity = (1 + 1/(gamma * Me^2)) * ...
    sqrt((2 * gamma / (gamma - 1)) * R_H2 * ...
    (1 - pe_p02^((gamma - 1) / gamma)));

%% ---------------- PERFORMANCE VS M2 ----------------

num_fLD = length(fLD_values);
num_M2 = length(M2_grid);

J_values = zeros(num_fLD, num_M2);
p02_p01_values = zeros(num_fLD, num_M2);
Isp_ratio = zeros(num_fLD, num_M2);
thrust_ratio = zeros(num_fLD, num_M2);

for j = 1:num_fLD

    fLD = fLD_values(j);

    [J_values(j,:), ...
     p02_p01_values(j,:), ...
     ~, ...
     Isp_ratio(j,:), ...
     thrust_ratio(j,:)] = compute_ntr_performance( ...
        M2_grid, fLD, gamma, T01, Tw_max, pe_p02, nozzle_factor_thrust);

end

%% ---------------- PLOT: ISP RATIO VS M2 ----------------

figure;
hold on;

for j = 1:num_fLD
    plot(M2_grid, Isp_ratio(j,:), 'LineWidth', 2);
end

xlabel('M_2');
ylabel('I_{sp}/I_{sp,max}');
title('Specific Impulse Ratio vs M_2');
legend(make_legend_labels(fLD_values), 'Location', 'best');
grid on;

save_figure_if_requested(SAVE_FIGURES, FIGURE_FOLDER, "isp_ratio_vs_m2.png");

%% ---------------- PLOT: THRUST RATIO VS M2 ----------------

figure;
hold on;

for j = 1:num_fLD
    plot(M2_grid, thrust_ratio(j,:), 'LineWidth', 2);
end

xlabel('M_2');
ylabel('\tau/(A_1 p_{01})');
title('Nondimensional Thrust Ratio vs M_2');
legend(make_legend_labels(fLD_values), 'Location', 'best');
grid on;

save_figure_if_requested(SAVE_FIGURES, FIGURE_FOLDER, "thrust_ratio_vs_m2.png");

%% ---------------- VERIFY OPTIMUM LOCATIONS ----------------
%
% Important distinction:
%
% The formula M2 = 1 / sqrt(1 + gamma*fL/D) optimizes the J(M2) term.
% It does not necessarily maximize the full thrust ratio because the full
% thrust ratio also includes pressure-loss effects through p02/p01.

fprintf('\n===== OPTIMUM M2 CHECK =====\n\n');

for j = 1:num_fLD

    fLD = fLD_values(j);

    % Theoretical optimum of J(M2)
    M2_opt_J_theory = 1 / sqrt(1 + gamma * fLD);

    % Numerical optimum of J(M2) from grid
    [~, idx_J] = max(J_values(j,:));
    M2_opt_J_grid = M2_grid(idx_J);

    % Numerical optimum of full thrust ratio from grid
    [~, idx_thrust] = max(thrust_ratio(j,:));
    M2_opt_thrust_grid = M2_grid(idx_thrust);

    fprintf('fL/D = %.1f\n', fLD);
    fprintf('Theoretical J-optimum M2      = %.4f\n', M2_opt_J_theory);
    fprintf('Grid-based J-optimum M2       = %.4f\n', M2_opt_J_grid);
    fprintf('Grid-based thrust optimum M2  = %.4f\n\n', M2_opt_thrust_grid);

end

%% ---------------- PERFORMANCE VS fL/D ----------------
%
% This section evaluates performance using the J-optimal M2 from the notes.

fLD_range = linspace(1, 5, 300);

M2_opt_J = zeros(size(fLD_range));
Isp_ratio_fLD = zeros(size(fLD_range));
thrust_ratio_fLD = zeros(size(fLD_range));

for i = 1:length(fLD_range)

    fLD = fLD_range(i);

    % J-optimal M2 from project notes
    M2_opt_J(i) = 1 / sqrt(1 + gamma * fLD);

    [~, ...
     ~, ...
     ~, ...
     Isp_ratio_fLD(i), ...
     thrust_ratio_fLD(i)] = compute_ntr_performance( ...
        M2_opt_J(i), fLD, gamma, T01, Tw_max, pe_p02, nozzle_factor_thrust);

end

%% ---------------- PLOT: ISP RATIO VS fL/D ----------------

figure;
plot(fLD_range, Isp_ratio_fLD, 'LineWidth', 2);

xlabel('fL/D');
ylabel('I_{sp}/I_{sp,max}');
title('Specific Impulse Ratio vs fL/D at J-Optimal M_2');
grid on;

save_figure_if_requested(SAVE_FIGURES, FIGURE_FOLDER, "isp_ratio_vs_fld.png");

%% ---------------- PLOT: THRUST RATIO VS fL/D ----------------

figure;
plot(fLD_range, thrust_ratio_fLD, 'LineWidth', 2);

xlabel('fL/D');
ylabel('\tau/(A_1 p_{01})');
title('Nondimensional Thrust Ratio vs fL/D at J-Optimal M_2');
grid on;

save_figure_if_requested(SAVE_FIGURES, FIGURE_FOLDER, "thrust_ratio_vs_fld.png");

%% ---------------- DESIGN POINT ----------------

% Design-point M2 using the J-optimal relation
M2_design = 1 / sqrt(1 + gamma * fLD_design);

[J_design, ...
 p02_p01_design, ...
 T02_design, ...
 Isp_ratio_design, ...
 thrust_ratio_design] = compute_ntr_performance( ...
    M2_design, fLD_design, gamma, T01, Tw_max, pe_p02, nozzle_factor_thrust);

% Required inlet area
A1 = thrust_required / (thrust_ratio_design * p01);

% Equivalent exhaust velocity
u_eq = nozzle_factor_velocity * sqrt(T02_design);

% Mass flow rate
mdot = thrust_required / u_eq;

% Area ratio at station 2
A2_At = area_mach(M2_design);

%% ---------------- PRINT DESIGN RESULTS ----------------

fprintf('===== DESIGN POINT RESULTS =====\n\n');

fprintf('Selected fL/D                     = %.2f\n', fLD_design);
fprintf('Design M2                         = %.4f\n', M2_design);
fprintf('J(M2)                             = %.4f\n', J_design);
fprintf('p02/p01                           = %.4f\n', p02_p01_design);
fprintf('T02                               = %.2f K\n', T02_design);
fprintf('Isp/Isp_max                       = %.4f\n', Isp_ratio_design);
fprintf('tau/(A1*p01)                      = %.4f\n', thrust_ratio_design);
fprintf('Exit Mach number, Me              = %.4f\n', Me);
fprintf('A2/At                             = %.4f\n\n', A2_At);

fprintf('===== SIZING RESULTS =====\n\n');

fprintf('Required thrust                   = %.2f N\n', thrust_required);
fprintf('Required inlet area, A1           = %.4f m^2\n', A1);
fprintf('Equivalent exhaust velocity, u_eq = %.2f m/s\n', u_eq);
fprintf('Mass flow rate, mdot              = %.2f kg/s\n\n', mdot);

%% ---------------- LOCAL FUNCTIONS ----------------

function area_ratio = isentropic_area_mach(M, gamma)
    % Computes the isentropic area-Mach relation A/A*

    area_ratio = (1 ./ M) .* ...
        ((2 ./ (gamma + 1)) .* ...
        (1 + ((gamma - 1) / 2) .* M.^2)) .^ ...
        ((gamma + 1) / (2 * (gamma - 1)));
end

function p_p0 = static_to_stagnation_pressure_ratio(M, gamma)
    % Computes p/p0 for isentropic flow

    p_p0 = (1 + ((gamma - 1) / 2) .* M.^2) .^ ...
        (-gamma / (gamma - 1));
end

function [J, p02_p01, T02, Isp_ratio, thrust_ratio] = compute_ntr_performance( ...
    M2, fLD, gamma, T01, Tw_max, pe_p02, nozzle_factor_thrust)

    % Computes NTR performance quantities for a given M2 and fL/D.
    %
    % Outputs:
    %   J             - Flow function from project notes
    %   p02_p01      - Stagnation pressure ratio
    %   T02          - Exit stagnation temperature
    %   Isp_ratio    - Isp/Isp_max
    %   thrust_ratio - tau/(A1*p01)

    pressure_exponent = (gamma - 1) / gamma;

    % Flow function J(M2)
    J = (M2 .* sqrt(1 + ((gamma - 1) / 2) .* M2.^2)) ./ ...
        (1 + gamma .* M2.^2 .* (1 + fLD));

    % Stagnation pressure ratio approximation for M1^2 << 1
    p02_p01 = ((1 + ((gamma - 1) / 2) .* M2.^2) .^ ...
        (gamma / (gamma - 1))) ./ ...
        (1 + gamma .* M2.^2 .* (1 + fLD));

    % Heat-exchanger stagnation temperature relation
    T02 = (T01 + 2 * fLD * Tw_max) / (1 + 2 * fLD);

    % Static pressure ratio relative to inlet stagnation pressure
    pe_p01 = pe_p02 .* p02_p01;

    % Specific impulse ratio
    Isp_ratio = sqrt((T02 / Tw_max) .* ...
        (1 - pe_p02^pressure_exponent) ./ ...
        (1 - pe_p01.^pressure_exponent));

    % Nondimensional thrust ratio
    thrust_ratio = gamma .* p02_p01 .* J .* nozzle_factor_thrust;
end

function labels = make_legend_labels(fLD_values)
    % Creates legend labels for fL/D values

    labels = cell(size(fLD_values));

    for k = 1:length(fLD_values)
        labels{k} = sprintf('fL/D = %.0f', fLD_values(k));
    end
end

function save_figure_if_requested(save_figures, folder_name, file_name)
    % Saves current figure only if SAVE_FIGURES is true

    if save_figures
        if ~exist(folder_name, 'dir')
            mkdir(folder_name);
        end

        saveas(gcf, fullfile(folder_name, file_name));
    end
end