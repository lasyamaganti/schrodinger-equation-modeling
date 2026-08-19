%% Schrodinger Equation Modeling
% Analytical and numerical modeling of quantum systems using MATLAB.
%
% Topics:
% - 1D Infinite Square Well
% - 2D Infinite Square Well
% - Finite Difference Method
% - Analytical vs. Numerical Eigenvalues
% - Convergence Analysis
% - 2D Harmonic Oscillator
%
% This script consolidates the MATLAB analysis used for the project
% "Physics and Applications of the Schrodinger Equation."

clear;
close all;
clc;

%% Physical Constants and Shared Parameters

me = 9.11e-31;        % Electron mass (kg)
eV = 1.602e-19;       % Joules per electron volt
hbar_J = 1.055e-34;   % Reduced Planck constant (J*s)

% Physical well length used for 1D analytical calculations
L_phys = 1e-9;        % meters

% Natural units used for numerical PDE sections
hbar = 1;
m = 1;
a = 1;


%% 1. 1D Infinite Square Well - Energy Eigenvalues

n = (1:5)';

En = (n.^2 .* pi^2 .* hbar_J^2) ./ ...
     (2 * me * L_phys^2);

E_eV = En / eV;

energy_table = table(n, En, E_eV, ...
    'VariableNames', {'n', 'Energy_J', 'Energy_eV'});

disp('1D Infinite Square Well Energy Eigenvalues');
disp(energy_table);


%% 2. 1D Infinite Square Well - Wavefunctions

offset = 3;
x = linspace(0, L_phys, 1000);

figure;
hold on;

for n = 1:5

    psi = sqrt(2 / L_phys) .* ...
          sin(n * pi * x / L_phys);

    plot(x, psi + (n - 1) * offset, ...
        'DisplayName', ['n = ' num2str(n)]);

end

title('Wavefunctions for the 1D Infinite Square Well');
xlabel('x (m)');
ylabel('\psi_n(x) + offset');
legend;
grid on;
hold off;


%% 3. 1D Infinite Square Well - Probability Densities

figure;
hold on;

for n = 1:5

    psi = sqrt(2 / L_phys) .* ...
          sin(n * pi * x / L_phys);

    prob = abs(psi).^2;

    plot(x, prob + (n - 1) * offset, ...
        'DisplayName', ['n = ' num2str(n)]);

end

title('Probability Densities for the 1D Infinite Square Well');
xlabel('x (m)');
ylabel('|\psi_n(x)|^2 + offset');
legend;
grid on;
hold off;


%% 4. Ground and First Excited State Comparison

figure;
hold on;

psi1 = sqrt(2 / L_phys) .* ...
       sin(pi * x / L_phys);

prob1 = abs(psi1).^2;

plot(x, prob1, ...
    'DisplayName', 'n = 1');

psi2 = sqrt(2 / L_phys) .* ...
       sin(2 * pi * x / L_phys);

prob2 = abs(psi2).^2;

plot(x, prob2, ...
    'DisplayName', 'n = 2');

title('Ground and First Excited State Probability Densities');
xlabel('x (m)');
ylabel('|\psi_n(x)|^2');
legend;
grid on;
hold off;


%% 5. 2D Infinite Square Well - Analytical Probability Densities

L = 1e-9;

x2 = linspace(0, L, 100);
y2 = linspace(0, L, 100);

[X2, Y2] = meshgrid(x2, y2);

states = [
    1, 1;
    1, 2;
    2, 1;
    2, 2;
    1, 3
];

numStatesAnalytical = size(states, 1);

figure('Position', [100, 100, 1200, 500]);

for i = 1:numStatesAnalytical

    nx = states(i, 1);
    ny = states(i, 2);

    E_scaled = nx^2 + ny^2;

    psi = (2 / L) .* ...
          sin(nx * pi * X2 / L) .* ...
          sin(ny * pi * Y2 / L);

    prob_density = abs(psi).^2;

    subplot(2, numStatesAnalytical, i);

    surf(X2, Y2, prob_density, ...
        'EdgeColor', 'none');

    axis tight;
    grid off;

    title(sprintf( ...
        '(n_x,n_y)=(%d,%d), E=%dE_0', ...
        nx, ny, E_scaled));

    xlabel('x');
    ylabel('y');
    zlabel('|\psi|^2');

    subplot(2, numStatesAnalytical, ...
        i + numStatesAnalytical);

    contourf(X2, Y2, prob_density, ...
        20, 'LineColor', 'none');

    axis tight;

    xlabel('x');
    ylabel('y');

end

sgtitle('Analytical Probability Densities for the 2D Infinite Square Well');


%% 6. 2D Infinite Square Well - Finite Difference Solution

N = 50;
h = a / (N + 1);

e = ones(N, 1);

T = spdiags([e -2*e e], ...
    -1:1, N, N);

I = speye(N);

Laplacian = ...
    (kron(I, T) + kron(T, I)) / h^2;

H = -(hbar^2 / (2*m)) * Laplacian;

numStates = 6;

[psi_vecs, E_mat] = ...
    eigs(H, numStates, 'smallestreal');

E_num = diag(E_mat);

[E_num, idx] = sort(E_num);
psi_vecs = psi_vecs(:, idx);

disp('Lowest Numerical Eigenvalues for N = 50');
disp(E_num);

x_num = linspace(h, a - h, N);
y_num = linspace(h, a - h, N);

[X_num, Y_num] = meshgrid(x_num, y_num);

psi1_num = reshape(psi_vecs(:,1), N, N);
psi2_num = reshape(psi_vecs(:,2), N, N);
psi3_num = reshape(psi_vecs(:,3), N, N);

P1 = abs(psi1_num).^2;
P2 = abs(psi2_num).^2;
P3 = abs(psi3_num).^2;

figure;

subplot(2,3,1);
surf(X_num, Y_num, P1);
shading interp;
title('Ground State');
xlabel('x');
ylabel('y');
zlabel('|\psi|^2');

subplot(2,3,2);
surf(X_num, Y_num, P2);
shading interp;
title('1st Excited State');
xlabel('x');
ylabel('y');
zlabel('|\psi|^2');

subplot(2,3,3);
surf(X_num, Y_num, P3);
shading interp;
title('2nd Excited State');
xlabel('x');
ylabel('y');
zlabel('|\psi|^2');

subplot(2,3,4);
contourf(X_num, Y_num, P1, 20);
colorbar;
title('Ground State Contour');
xlabel('x');
ylabel('y');

subplot(2,3,5);
contourf(X_num, Y_num, P2, 20);
colorbar;
title('1st Excited State Contour');
xlabel('x');
ylabel('y');

subplot(2,3,6);
contourf(X_num, Y_num, P3, 20);
colorbar;
title('2nd Excited State Contour');
xlabel('x');
ylabel('y');

sgtitle('Numerical Probability Densities for the 2D Infinite Square Well');


%% 7. Analytical vs. Numerical Probability Densities

P11_ana = (2/a)^2 .* ...
    sin(pi * X_num / a).^2 .* ...
    sin(pi * Y_num / a).^2;

P12_ana = (2/a)^2 .* ...
    sin(pi * X_num / a).^2 .* ...
    sin(2*pi * Y_num / a).^2;

P21_ana = (2/a)^2 .* ...
    sin(2*pi * X_num / a).^2 .* ...
    sin(pi * Y_num / a).^2;

figure;

subplot(3,2,1);
contourf(X_num, Y_num, P1, 20);
colorbar;
title('Numerical (1,1)');
xlabel('x');
ylabel('y');

subplot(3,2,2);
contourf(X_num, Y_num, P11_ana, 20);
colorbar;
title('Analytical (1,1)');
xlabel('x');
ylabel('y');

subplot(3,2,3);
contourf(X_num, Y_num, P2, 20);
colorbar;
title('Numerical Excited State');
xlabel('x');
ylabel('y');

subplot(3,2,4);
contourf(X_num, Y_num, P12_ana, 20);
colorbar;
title('Analytical (1,2)');
xlabel('x');
ylabel('y');

subplot(3,2,5);
contourf(X_num, Y_num, P3, 20);
colorbar;
title('Numerical Excited State');
xlabel('x');
ylabel('y');

subplot(3,2,6);
contourf(X_num, Y_num, P21_ana, 20);
colorbar;
title('Analytical (2,1)');
xlabel('x');
ylabel('y');

sgtitle('Analytical vs. Numerical Probability Densities');


%% 8. Finite Difference Convergence Study

N_values = [30 50 100];

errors = zeros(size(N_values));
E_ground_num = zeros(size(N_values));

E_exact = ...
    (hbar^2 * pi^2 / (2*m*a^2)) * ...
    (1^2 + 1^2);

for k = 1:length(N_values)

    N = N_values(k);

    h = a / (N + 1);

    e = ones(N,1);

    T = spdiags([e -2*e e], ...
        -1:1, N, N);

    I = speye(N);

    Laplacian = ...
        (kron(I,T) + kron(T,I)) / h^2;

    H = -(hbar^2 / (2*m)) * Laplacian;

    E0 = eigs(H, 1, 'smallestreal');

    E_ground_num(k) = E0;

    errors(k) = ...
        abs((E0 - E_exact) / E_exact) * 100;

end

convergence_table = table( ...
    N_values', ...
    E_ground_num', ...
    repmat(E_exact, length(N_values), 1), ...
    errors', ...
    'VariableNames', ...
    {'N','Numerical_E0','Exact_E0','Percent_Error'});

disp('Finite Difference Convergence Study');
disp(convergence_table);

figure;

plot(N_values, errors, ...
    '-o', ...
    'LineWidth', 2, ...
    'MarkerSize', 8);

xlabel('Grid Points N');
ylabel('Percent Error (%)');
title('Convergence of Ground State Energy');
grid on;


%% 9. 2D Harmonic Oscillator - Analytical Probability Densities

[x_ho, y_ho] = ...
    meshgrid(linspace(-4, 4, 200));

states_ho = [
    0, 0;
    1, 0;
    0, 1;
    1, 1;
    2, 0
];

figure;

for i = 1:5

    nx = states_ho(i,1);
    ny = states_ho(i,2);

    psi_x = ...
        (1 / sqrt(2^nx * factorial(nx))) .* ...
        hermiteH(nx, x_ho) .* ...
        exp(-x_ho.^2 / 2);

    psi_y = ...
        (1 / sqrt(2^ny * factorial(ny))) .* ...
        hermiteH(ny, y_ho) .* ...
        exp(-y_ho.^2 / 2);

    prob = abs(psi_x .* psi_y).^2;

    subplot(2,3,i);

    imagesc(prob);
    axis square;

    title(sprintf( ...
        'State (%d,%d)', ...
        nx, ny));

end

sgtitle('Analytical Probability Densities for the 2D Harmonic Oscillator');


%% 10. 2D Harmonic Oscillator - Numerical Finite Difference Solution

xmin = -4;
xmax = 4;

ymin = -4;
ymax = 4;

N = 60;

x = linspace(xmin, xmax, N);
y = linspace(ymin, ymax, N);

dx = x(2) - x(1);
dy = y(2) - y(1);

[X, Y] = meshgrid(x, y);

ex = ones(N,1);

Dxx = spdiags( ...
    [ex -2*ex ex], ...
    [-1 0 1], ...
    N, N) / dx^2;

Dyy = spdiags( ...
    [ex -2*ex ex], ...
    [-1 0 1], ...
    N, N) / dy^2;

Ix = speye(N);
Iy = speye(N);

Laplacian = ...
    kron(Iy, Dxx) + ...
    kron(Dyy, Ix);

V = 0.5 .* (X.^2 + Y.^2);

Vvec = V(:);

Vmat = spdiags( ...
    Vvec, 0, N^2, N^2);

H = -0.5 .* Laplacian + Vmat;

numEigs = 5;

opts.tol = 1e-10;
opts.maxit = 1000;

[Psi, E] = ...
    eigs(H, numEigs, 'smallestreal', opts);

Evals_num = diag(E);

[Evals_num, idx] = sort(Evals_num);

Psi = Psi(:, idx);

Evals_exact = [1; 2; 2; 3; 3];

figure;

for k = 1:numEigs

    psi_k = Psi(:,k);

    psi2D = reshape(psi_k, N, N);

    norm_factor = ...
        sqrt(sum(abs(psi2D(:)).^2) * dx * dy);

    psi2D = psi2D / norm_factor;

    prob_density = abs(psi2D).^2;

    subplot(2,3,k);

    imagesc(x, y, prob_density);

    axis xy;
    axis square;

    colorbar;

    xlabel('x');
    ylabel('y');

    title(sprintf( ...
        'State %d, E = %.4f', ...
        k, Evals_num(k)));

end

sgtitle('Numerical Probability Densities for the Lowest Five Eigenstates');


%% 11. Harmonic Oscillator Eigenvalue Comparison

comparison_table = table( ...
    (1:numEigs)', ...
    Evals_num, ...
    Evals_exact, ...
    abs(Evals_num - Evals_exact), ...
    'VariableNames', ...
    {'State','Numerical','Analytical','AbsError'});

disp('2D Harmonic Oscillator Eigenvalue Comparison');
disp(comparison_table);
