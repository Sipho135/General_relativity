function [] = Gravitational_effect_animation(polarization, outputDir)
    % Prescribed orbit and schematic wave surface; not a merger solver.
    if nargin < 1
        polarization = '+';
    end
    if nargin < 2
        outputDir = 'outputs';
    end
    polarizationPattern(0, 0, polarization); % Validate before side effects.
    if ~exist(outputDir, 'dir')
        mkdir(outputDir);
    end
    lapse = 0.05;
    phase_dif = 2*pi:-pi/12:pi/12;
    Psi = zeros(31, 31);
    Theta = logspace(0, log10(12*pi), 865);
    Radius = 12*pi + 1 - Theta;
    U = [log(Radius) .* cos(Theta); log(Radius) .* sin(Theta)];
    Rm = @(angle)[cos(angle), -sin(angle); sin(angle), cos(angle)];
    V = Rm(pi) * U;
    [Y, Z] = meshgrid(1:31, 1:31);
    h = figure;
    set(h, 'Position', get(0, 'screensize'), 'Color', [0 0 0]);
    binarySystemGIF(fullfile(outputDir, 'Binary_system.gif'), h, U, V, lapse);
    if strcmp(polarization, '+')
        modeName = 'plus';
    else
        modeName = 'cross';
    end
    fileName = fullfile(outputDir, ['Gravitational_effect_' modeName '.gif']);
    deformationGIF(fileName, h, Psi, phase_dif, Y, Z, U, V, Rm, lapse, polarization);
end
