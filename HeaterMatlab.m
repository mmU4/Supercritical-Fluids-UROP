clc
clear
close all

% Wire selection

wiretype = 'measured';

switch wiretype
    case 'thin'
        R_per_m = 8.678;               % Resistance per meter [Ohm/m]
        d_wire = 0.00146;              % Wire diameter [m] for 0.4mm NiCr
    case 'thick'
        R_per_m = 1.389;               % Resistance per meter [Ohm/m]
        d_wire = 0.00174;               % Wire diameter [m] for 1mm NiCr
    case 'new'
        R_per_m = 3.857;               % Resistance per meter [Ohm/m]
        d_wire = 0.00155;              % Wire diameter [m] for 1mm NiCr

    case 'measured'
        R_per_m = 1.8;               % Resistance per meter [Ohm/m]
        d_wire = 0.00175;            % Wire diameter [m] for 1mm NiCr
    otherwise
        error('Wrong wire type')
end

% Constants

h = 10;                          % Convective heat transfer coefficient [W/m^2K]
T_air = 298;                     % Air temperature [K]
P_target = 2500;                 % Power [W]
V = 50;                          % Voltage
epsilon = 0.8;                   % Emissivity of fibreglass (?)
sigma = 5.670367e-8;             % Stefan-Boltzmann constant [W/m^2K^4]

% Wire Spiral Dimensions #1mm

P_Wire = 0.0075;                   % Pitch [m]
D_tube = 0.0127;                  % Tube External Diameter [m]
D_wirespiral = D_tube + d_wire;     % Spiral Diameter (wire inclusive) [m]
H_Tube = 2.950;                     % Height of spiral (Tube Length) [m]

L_wirespiral = (H_Tube/P_Wire) * sqrt((pi * D_wirespiral)^2 + P_Wire^2);

% Heater Spiral Dimensions #1mm

D_heaterspiral = 0.25;           % Diameter of heater spiral
P_Heater = 0.130;                % Pitch of heater spiral
H_Heater = 0.50;                 % Height of heater (Dimension)

% Tube Spiral Calculation #1mm

L_tube  = (H_Heater/P_Heater) * sqrt((pi*D_heaterspiral)^2 + P_Heater^2);
L_tube - H_Tube;

I_total = P_target/V;              % Total current from Ohm's Law

N_range = 1:1:20;                  % Number of segments

T_results = NaN(length(N_range));  % Temperature matrix
L_results=T_results;

% Main loop encompassing electrical calculations

for i = 1:length(N_range)
    N = N_range(i);
    I_wire = I_total/N;
    R_segment = V/I_wire;
    L_results(i) = R_segment/R_per_m;
    R_total = R_segment / N;

    % Surface area (assume total length = N * l)
    A = pi * d_wire * L_results(i) * N;

    % Power balance function
    fun = @(T_wire) ...
        h * A * (T_wire - T_air) + ...
        epsilon * sigma * A * (T_wire.^4) - P_target;

    T_guess = T_air + 100;
    try
        T_wire = fzero(fun, T_guess);
    catch
        T_wire = NaN; % For failed cases
    end

    if T_wire > 0
        T_results(i) = T_wire;
    end
end

figure
plot(N_range,T_results,'.')
hold on
yline(873)
ylabel('Temperature [K]');

yyaxis("right")
ylabel('Segment Length [m]');

plot(N_range,L_results,'.')

xlabel('Number of Segments');
title(['Wire Temperature [K] Power Input: [' num2str(P_target) ' W]']);
