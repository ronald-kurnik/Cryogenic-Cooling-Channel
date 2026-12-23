% Cryogenic channel with radiation BC on outer top surface
clear; clc; close all;

W = 0.008; H = 0.008;
wc = 0.004; hc = 0.004;
x1 = (W-wc)/2; x2 = x1 + wc;
y1 = (H-hc)/2; y2 = y1 + hc;

nx = 81; ny = 81;
x = linspace(0, W, nx); y = linspace(0, H, ny);
[X, Y] = meshgrid(x, y);
dx = x(2)-x(1); dy = y(2)-y(1);

% Solid & cooling
k_solid = 15;          % W/m·K (steel)
h_conv  = 500;         % W/m²·K (channel)
T_fluid = 20;          % K

% Radiation parameters (top surface)
epsilon = 0.2;                         % emissivity (typical polished metal ~0.1-0.3; oxidized higher)
sigma   = 5.670374419e-8;              % Stefan-Boltzmann [W/m²·K^4]
T_sur   = 300;                         % surroundings temperature [K] (e.g. room-temp shield or vessel)
% optional extra applied flux
q_applied = 5000;                         % W/m² (set >0 if you also want an imposed flux)

fluid = (X >= x1 & X <= x2 & Y >= y1 & Y <= y2);
solid = ~fluid;

T = T_fluid * ones(ny, nx);

for iter = 1:20000
    Tnew = T;
    
    % Solid conduction (Jacobi)
    for j = 2:ny-1
        for i = 2:nx-1
            if solid(j,i)
                Tnew(j,i) = 0.25*(T(j,i+1) + T(j,i-1) + T(j+1,i) + T(j-1,i));
            end
        end
    end
    
    % Bottom, left, right: insulated
    Tnew(1, :)   = Tnew(2, :);
    Tnew(:, 1)   = Tnew(:, 2);
    Tnew(:, end) = Tnew(:, end-1);
    
    % Top surface: radiation (+ optional applied flux)
    % Energy balance: -k dT/dy = q_applied + epsilon*sigma*(T_sur^4 - T^4)
    % => T_surface = T_inner + (dy/k)*q_net
    for i = 1:nx
        T_surf_old = T(end, i);
        q_rad = epsilon * sigma * (T_sur^4 - T_surf_old^4);
        q_net = q_applied + q_rad;
        Tnew(end, i) = Tnew(end-1, i) + (dy / k_solid) * q_net;
    end
    
    % Channel-wall convective BCs
    for j = 2:ny-1
        for i = 2:nx-1
            if ~solid(j,i), continue; end
            if i < nx && fluid(j, i+1)
                Tnew(j,i) = (k_solid/dx * T(j, i-1) + h_conv * T_fluid) / (k_solid/dx + h_conv);
            elseif i > 1 && fluid(j, i-1)
                Tnew(j,i) = (k_solid/dx * T(j, i+1) + h_conv * T_fluid) / (k_solid/dx + h_conv);
            elseif j < ny && fluid(j+1, i)
                Tnew(j,i) = (k_solid/dy * T(j-1, i) + h_conv * T_fluid) / (k_solid/dy + h_conv);
            elseif j > 1 && fluid(j-1, i)
                Tnew(j,i) = (k_solid/dy * T(j+1, i) + h_conv * T_fluid) / (k_solid/dy + h_conv);
            end
        end
    end
    
    % Enforce left-right symmetry
    Tnew = 0.5 * (Tnew + fliplr(Tnew));
    
    err = max(abs(Tnew(:) - T(:)));
    T = Tnew;
    
    if mod(iter, 2000) == 0
        fprintf('Iter %5d   max|ΔT| = %.3e   T_top_max = %.2f K\n', ...
                iter, err, max(T(end,:)));
    end
    if err < 1e-7
        fprintf('Converged at iteration %d\n', iter);
        break;
    end
end

% Plot
figure;
contourf(X*1000, Y*1000, T, 40, 'LineColor', 'none');
colorbar; colormap(jet); axis equal tight;
hold on;
rectangle('Position', [x1*1000 y1*1000 wc*1000 hc*1000], ...
          'EdgeColor', 'w', 'LineWidth', 1.5);
xlabel('x [mm]'); ylabel('y [mm]');
title(sprintf('T [K]  radiation to %g K,  \\epsilon=%g,  k=%g', T_sur, epsilon, k_solid));
clim([T_fluid max(T(:))]);

fprintf('\nPeak solid temperature = %.2f K\n', max(T(solid)));
fprintf('Top-surface max T      = %.2f K\n', max(T(end,:)));
fprintf('Rise above coolant     = %.2f K\n', max(T(solid)) - T_fluid);