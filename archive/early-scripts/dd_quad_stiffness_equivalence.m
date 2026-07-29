%% DD <-> Quad stiffness equivalence (CLT A-matrix matching)
% Author: ChatGPT
% Notes:
% - Matches in-plane stiffness A (not strength).
% - Quad is modeled as an "orientation mixture" by ply percentage (fast).
% - DD is modeled as repeated 4-ply Staggered-1 block: [phi, -psi, -phi, psi]_r.
% - You can switch to explicit quad stacking if you want; this is the simplest method.

clear; clc;

%% 1) Material (UD lamina) properties (edit these)
mat.E1  = 135e9;     % Pa
mat.E2  = 10e9;      % Pa
mat.G12 = 5e9;       % Pa
mat.nu12 = 0.3;      % -
t_ply = 0.125e-3;    % ply thickness (m) (standard). Thin ply ~0.06e-3

% Derived nu21
mat.nu21 = mat.nu12 * mat.E2 / mat.E1;

%% 2) Define the target QUAD by ply fractions (must sum to 1)
% Quad angles are: 0, +45, -45, 90.
% Typical QI-quad benchmark: 25% [0], 50% [±45], 25% [90]
quad.frac0   = 0.25;
quad.frac45  = 0.25;  % +45
quad.fracm45 = 0.25;  % -45
quad.frac90  = 0.25;

% Total thickness doesn't matter if you compare normalized ratios,
% but we keep a nominal total thickness for A (A scales with h).
h_total = 2.5e-3;     % example (m). Use whatever; ratios are thickness-invariant.

A_quad = A_from_quad_fractions(mat, h_total, quad);

%% 3) DD definition
% Choose repeats r (each repeat is 4 plies)
r = 6;                       % repeats
t_ply_dd = t_ply;            % if thin ply, set e.g. 0.06e-3
stacking = 'staggered1';     % only staggered1 implemented in this demo

%% 4) Angle sweep for DD to match QUAD A ratios
phi_grid = 0:2.5:90;     % deg
psi_grid = 0:2.5:90;     % deg

% Normalize targets to reduce thickness dependence
target = A_to_feature(A_quad);

best.err = inf;
best.phi = NaN;
best.psi = NaN;
best.A   = [];

for phi = phi_grid
    for psi = psi_grid
        if psi < phi
            continue; % optional constraint (order angles)
        end

        A_dd = A_from_DD(mat, t_ply_dd, r, phi, psi, stacking);

        feat = A_to_feature(A_dd);

        % error metric: weighted least squares of normalized features
        % You can tweak weights depending on what you care about.
        w = [1, 1, 0.5]; % [A11/A66, A22/A66, A12/A66]
        err = sum( w .* (feat - target).^2 );

        if err < best.err
            best.err = err;
            best.phi = phi;
            best.psi = psi;
            best.A   = A_dd;
        end
    end
end

%% 5) Report result
fprintf('=== Quad target features (A normalized) ===\n');
disp_feature(target);

fprintf('\n=== Best DD match found ===\n');
fprintf('phi = %.2f deg, psi = %.2f deg, r = %d (plies = %d)\n', best.phi, best.psi, r, 4*r);
fprintf('error metric = %.4e\n', best.err);

feat_best = A_to_feature(best.A);
disp_feature(feat_best);

fprintf('\nA_quad (N/m):\n'); disp(A_quad);
fprintf('A_dd   (N/m):\n'); disp(best.A);

%% ===== Helper functions =====

function Q = Q_lamina(mat)
% Plane stress reduced stiffness matrix Q for a UD lamina
E1 = mat.E1; E2 = mat.E2; G12 = mat.G12; nu12 = mat.nu12; nu21 = mat.nu21;
den = 1 - nu12*nu21;
Q11 = E1/den;
Q22 = E2/den;
Q12 = nu12*E2/den;
Q66 = G12;
Q = [Q11 Q12 0;
     Q12 Q22 0;
     0   0   Q66];
end

function Qb = Qbar(mat, theta_deg)
% Transformed reduced stiffness matrix Qbar for a ply at angle theta (deg)
Q = Q_lamina(mat);

m = cosd(theta_deg);
n = sind(theta_deg);

Q11 = Q(1,1); Q22 = Q(2,2); Q12 = Q(1,2); Q66 = Q(3,3);

Qb11 = Q11*m^4 + 2*(Q12+2*Q66)*m^2*n^2 + Q22*n^4;
Qb22 = Q11*n^4 + 2*(Q12+2*Q66)*m^2*n^2 + Q22*m^4;
Qb12 = (Q11+Q22-4*Q66)*m^2*n^2 + Q12*(m^4+n^4);
Qb16 = (Q11 - Q12 - 2*Q66)*m^3*n - (Q22 - Q12 - 2*Q66)*m*n^3;
Qb26 = (Q11 - Q12 - 2*Q66)*m*n^3 - (Q22 - Q12 - 2*Q66)*m^3*n;
Qb66 = (Q11+Q22-2*Q12-2*Q66)*m^2*n^2 + Q66*(m^4+n^4);

Qb = [Qb11 Qb12 Qb16;
      Qb12 Qb22 Qb26;
      Qb16 Qb26 Qb66];
end

function A = A_from_quad_fractions(mat, h_total, quad)
% A-matrix from quad ply fractions (mixture approach)
% A = sum_k (Qbar_k * h_k), where h_k = frac_k * h_total.
A = zeros(3,3);
A = A + Qbar(mat, 0)    * (quad.frac0   * h_total);
A = A + Qbar(mat, 45)   * (quad.frac45  * h_total);
A = A + Qbar(mat, -45)  * (quad.fracm45 * h_total);
A = A + Qbar(mat, 90)   * (quad.frac90  * h_total);

% Note: This represents in-plane stiffness based on orientation content,
% not the exact stacking order effect (stacking affects B, D, not A).
end

function A = A_from_DD(mat, t_ply, r, phi, psi, stacking)
% A-matrix for DD laminate using a 4-ply block repeated r times.
% Staggered-1 block: [phi, -psi, -phi, psi]
if strcmpi(stacking, 'staggered1')
    block = [phi, -psi, -phi, psi];
else
    error('Only staggered1 implemented. Add other sequences if needed.');
end

angles = repmat(block, 1, r);     % 1 x (4r)
N = numel(angles);

A = zeros(3,3);
for k = 1:N
    A = A + Qbar(mat, angles(k)) * t_ply;
end
end

function feat = A_to_feature(A)
% Convert A matrix to normalized feature vector for matching.
% Using ratios makes it thickness-insensitive.
A11 = A(1,1); A22 = A(2,2); A12 = A(1,2); A66 = A(3,3);
feat = [A11/A66, A22/A66, A12/A66];
end

function disp_feature(feat)
fprintf('A11/A66 = %.6f\n', feat(1));
fprintf('A22/A66 = %.6f\n', feat(2));
fprintf('A12/A66 = %.6f\n', feat(3));
end
