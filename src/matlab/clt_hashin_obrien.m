%% CLT_OBrien_4Families_FIXED_WITH_HASHIN_FULL_PLUS_E1.m
% FULL vs REDUCED (constant thickness) + O'Brien G
% Original fiber-tension-only check kept
% Added:
%   - Total Hashin FPF
%   - Fibre-tension-only Hashin FPF
%   - Local fibre-direction strain e1 at experimental failure ex
% Fixed:
%   - Hashin load scaling uses LF = 1/sqrt(FI)
%   - Fibre-tension-only result is taken from F_ft only
%   - Removed stray "2" bug

clear; clc; close all; clear functions;

%% =========================
% MATERIAL (1-2 axes) (MPa)
% =========================
E1   = 95300;   % MPa
E2   = 6110;    % MPa
G12  = 2470;    % MPa
nu12 = 0.30;    % -

% Strengths from your characterisation table
Xt   = 1507;    % MPa (fiber tensile strength)
Yt   = 35.2;    % MPa (transverse tensile strength)
S    = 57.9;    % MPa (in-plane shear strength)

% Rough placeholders for missing compression allowables
Xc   = 1200;    % MPa
Yc   = 140;     % MPa

%% =========================
% GEOMETRY / TEST
% =========================
t_ply = 0.03;     % mm
b     = 16.2;     % mm specimen width

% O'Brien: number of delamination interfaces
nInterfaces = 2;  % 2 if both surfaces delaminate together

%% =========================
% EXPERIMENTAL MEAN FAILURE STRAIN ex (%) FOR 4 FULL ARCHITECTURES
% =========================
% Replace these if you later update the mean values
expExFail_pct = struct();
expExFail_pct.QI_FULL         = 1.424502;   % dispersed QI
expExFail_pct.DD_FULL         = 1.432486;   % dispersed DD
expExFail_pct.QI_BLOCKED_FULL = 1.470871;   % blocked QI
expExFail_pct.DD_BLOCKED_FULL = 1.550197;   % blocked DD

%% =========================
% DEFINE LAYUPS (angles in degrees)
% =========================
% --- DISPERSED QI ---
theta_QI_full = [ ...
    45 0 -45 90  45 0 -45 90  45 0 -45 90  45 0 -45 90 ...
    90 -45 0 45  90 -45 0 45  90 -45 0 45  90 -45 0 45 ];

% --- DISPERSED DD ---
theta_DD_full = [ ...
    67.5  22.5 -22.5 -67.5  67.5  22.5 -22.5 -67.5 ...
    67.5  22.5 -22.5 -67.5  67.5  22.5 -22.5 -67.5 ...
   -67.5 -22.5  22.5  67.5 -67.5 -22.5  22.5  67.5 ...
   -67.5 -22.5  22.5  67.5 -67.5 -22.5  22.5  67.5 ];

% --- BLOCKED QI ---
theta_QI_blocked_half = [ ...
    45 45 45 45  ...
     0  0  0  0  ...
   -45 -45 -45 -45 ...
    90 90 90 90 ];
theta_QI_blocked = [theta_QI_blocked_half, fliplr(theta_QI_blocked_half)];

% --- BLOCKED DD ---
theta_DD_blocked_half = [ ...
    67.5 67.5 67.5 67.5 ...
    22.5 22.5 22.5 22.5 ...
   -22.5 -22.5 -22.5 -22.5 ...
   -67.5 -67.5 -67.5 -67.5 ];
theta_DD_blocked = [theta_DD_blocked_half, fliplr(theta_DD_blocked_half)];

% Thickness vectors
t_QI     = t_ply * ones(size(theta_QI_full));
t_DD     = t_ply * ones(size(theta_DD_full));
t_QI_blk = t_ply * ones(size(theta_QI_blocked));
t_DD_blk = t_ply * ones(size(theta_DD_blocked));

%% =========================
% "Reduced" (E*) definition (constant thickness):
%   - DISPERSED: inactive first 1 + last 1 ply
%   - BLOCKED:   inactive first 4 + last 4 plies
% =========================
inactive_firstLast1_QI     = inactive_first_last_1(theta_QI_full);
inactive_firstLast1_DD     = inactive_first_last_1(theta_DD_full);

inactive_firstLast4_QI_blk = inactive_first_last_4(theta_QI_blocked);
inactive_firstLast4_DD_blk = inactive_first_last_4(theta_DD_blocked);

%% =========================
% BUILD CASES (FULL + REDUCED) WITH CONSTANT THICKNESS
% =========================
cases = struct('name',{},'theta',{},'t',{},'inactive',{},'ABD',{});

% ---- Dispersed QI ----
cases(end+1).name     = 'QI_FULL';
cases(end).theta      = theta_QI_full;
cases(end).t          = t_QI;
cases(end).inactive   = false(numel(theta_QI_full),1);
cases(end).ABD        = build_ABD_constantT(cases(end).theta, cases(end).t, cases(end).inactive, E1, E2, G12, nu12);

cases(end+1).name     = 'QI_REDUCED_firstLast1';
cases(end).theta      = theta_QI_full;
cases(end).t          = t_QI;
cases(end).inactive   = inactive_firstLast1_QI;
cases(end).ABD        = build_ABD_constantT(cases(end).theta, cases(end).t, cases(end).inactive, E1, E2, G12, nu12);

% ---- Dispersed DD ----
cases(end+1).name     = 'DD_FULL';
cases(end).theta      = theta_DD_full;
cases(end).t          = t_DD;
cases(end).inactive   = false(numel(theta_DD_full),1);
cases(end).ABD        = build_ABD_constantT(cases(end).theta, cases(end).t, cases(end).inactive, E1, E2, G12, nu12);

cases(end+1).name     = 'DD_REDUCED_firstLast1';
cases(end).theta      = theta_DD_full;
cases(end).t          = t_DD;
cases(end).inactive   = inactive_firstLast1_DD;
cases(end).ABD        = build_ABD_constantT(cases(end).theta, cases(end).t, cases(end).inactive, E1, E2, G12, nu12);

% ---- Blocked QI ----
cases(end+1).name     = 'QI_BLOCKED_FULL';
cases(end).theta      = theta_QI_blocked;
cases(end).t          = t_QI_blk;
cases(end).inactive   = false(numel(theta_QI_blocked),1);
cases(end).ABD        = build_ABD_constantT(cases(end).theta, cases(end).t, cases(end).inactive, E1, E2, G12, nu12);

cases(end+1).name     = 'QI_BLOCKED_REDUCED_firstLast4';
cases(end).theta      = theta_QI_blocked;
cases(end).t          = t_QI_blk;
cases(end).inactive   = inactive_firstLast4_QI_blk;
cases(end).ABD        = build_ABD_constantT(cases(end).theta, cases(end).t, cases(end).inactive, E1, E2, G12, nu12);

% ---- Blocked DD ----
cases(end+1).name     = 'DD_BLOCKED_FULL';
cases(end).theta      = theta_DD_blocked;
cases(end).t          = t_DD_blk;
cases(end).inactive   = false(numel(theta_DD_blocked),1);
cases(end).ABD        = build_ABD_constantT(cases(end).theta, cases(end).t, cases(end).inactive, E1, E2, G12, nu12);

cases(end+1).name     = 'DD_BLOCKED_REDUCED_firstLast4';
cases(end).theta      = theta_DD_blocked;
cases(end).t          = t_DD_blk;
cases(end).inactive   = inactive_firstLast4_DD_blk;
cases(end).ABD        = build_ABD_constantT(cases(end).theta, cases(end).t, cases(end).inactive, E1, E2, G12, nu12);

%% =========================
% USER INPUT: choose family + load
% =========================
disp("Choose laminate family to analyze with O'Brien (FULL vs REDUCED):");
disp("  1) QI dispersed  (QI_FULL vs QI_REDUCED_firstLast1)");
disp("  2) DD dispersed  (DD_FULL vs DD_REDUCED_firstLast1)");
disp("  3) QI BLOCKED    (QI_BLOCKED_FULL vs QI_BLOCKED_REDUCED_firstLast4)");
disp("  4) DD BLOCKED    (DD_BLOCKED_FULL vs DD_BLOCKED_REDUCED_firstLast4)");
fam = input("Select 1..4: ");
assert(ismember(fam,[1 2 3 4]), "Invalid selection.");

disp("Load input mode:");
disp("  1) Input laminate nominal stress sigma_x (MPa)");
disp("  2) Input machine force F (N)");
modeLoad = input("Choose 1 or 2: ");
assert(modeLoad==1 || modeLoad==2, "Invalid selection.");

if modeLoad == 1
    sigma_x_in = input("Enter laminate nominal stress sigma_x (MPa): ");
    F_in = NaN;
else
    F_in = input("Enter machine force F (N): ");
    sigma_x_in = NaN;
end

% Map selection to (full,reduced)
switch fam
    case 1
        fullName = 'QI_FULL';
        redName  = 'QI_REDUCED_firstLast1';
    case 2
        fullName = 'DD_FULL';
        redName  = 'DD_REDUCED_firstLast1';
    case 3
        fullName = 'QI_BLOCKED_FULL';
        redName  = 'QI_BLOCKED_REDUCED_firstLast4';
    case 4
        fullName = 'DD_BLOCKED_FULL';
        redName  = 'DD_BLOCKED_REDUCED_firstLast4';
end

idxFull = getCaseIdx(cases, fullName);
idxRed  = getCaseIdx(cases, redName);
assert(~isempty(idxFull) && ~isempty(idxRed), "Could not find case mapping.");

caseFull = cases(idxFull);
caseRed  = cases(idxRed);

fprintf("\nInactive plies (FULL)   = %d / %d\n", nnz(caseFull.inactive), numel(caseFull.inactive));
fprintf("Inactive plies (REDUCED)= %d / %d\n\n", nnz(caseRed.inactive),  numel(caseRed.inactive));

%% =========================
% RUN ORIGINAL CLT FOR FULL + REDUCED
% =========================
outFull = run_CLT_tensionOnly(caseFull.ABD, caseFull.theta, caseFull.t, caseFull.inactive, ...
                              E1, E2, G12, nu12, Xt, b, modeLoad, sigma_x_in, F_in);

outRed  = run_CLT_tensionOnly(caseRed.ABD,  caseRed.theta,  caseRed.t,  caseRed.inactive, ...
                              E1, E2, G12, nu12, Xt, b, modeLoad, sigma_x_in, F_in);

%% =========================
% RUN HASHIN FOR FULL + REDUCED
% =========================
outFull_Hashin = run_CLT_HashinFPF(caseFull.ABD, caseFull.theta, caseFull.t, caseFull.inactive, ...
    E1, E2, G12, nu12, Xt, Xc, Yt, Yc, S, b, modeLoad, sigma_x_in, F_in);

outRed_Hashin = run_CLT_HashinFPF(caseRed.ABD, caseRed.theta, caseRed.t, caseRed.inactive, ...
    E1, E2, G12, nu12, Xt, Xc, Yt, Yc, S, b, modeLoad, sigma_x_in, F_in);

%% =========================
% O'BRIEN: compute G from E_lam and E*
% =========================
sigma = outFull.sigma_x;    % MPa
T     = outFull.h;          % mm

E_lam  = outFull.Ex_lam;    % MPa
E_star = outRed.Ex_lam;     % MPa

G_oneInterface = (sigma^2 * T / 2) * (1/E_star - 1/E_lam); % N/mm
G_total = nInterfaces * G_oneInterface;

%% =========================
% PRINT SUMMARY
% =========================
disp(" ");
disp("================= SUMMARY =================");
fprintf("Selection: %s\n", fullName);
fprintf("Nominal applied: sigma_x = %.3f MPa\n", sigma);
fprintf("Thickness T = %.4f mm, width b = %.2f mm\n", T, b);

fprintf("\nFULL case (original fiber-tension-only): %s\n", caseFull.name);
fprintf("  Ex_lam = %.3f MPa (%.3f GPa)\n", outFull.Ex_lam, outFull.Ex_lam/1000);
fprintf("  Max FI (fiber tension only) = %.4f at ply %d (theta=%.1f deg)\n", ...
    outFull.maxFI, outFull.maxFI_ply, outFull.maxFI_theta);
fprintf("  FPF load factor LF = %.3f\n", outFull.LF);
fprintf("  F_max (FPF, fiber tension only) = %.3f N (%.3f kN)\n", outFull.F_max, outFull.F_max/1000);

fprintf("\nREDUCED case (original): %s  (E* meaning: selected surface plies inactive)\n", caseRed.name);
fprintf("  Ex_* = %.3f MPa (%.3f GPa)\n", outRed.Ex_lam, outRed.Ex_lam/1000);

fprintf("\nHASHIN TOTAL FPF (FULL case):\n");
fprintf("  Ex_lam = %.3f MPa (%.3f GPa)\n", outFull_Hashin.Ex_lam, outFull_Hashin.Ex_lam/1000);
fprintf("  Max Hashin total FI = %.4f at ply %d (theta=%.1f deg), mode = %s\n", ...
    outFull_Hashin.maxFI_total, outFull_Hashin.maxFI_total_ply, outFull_Hashin.maxFI_total_theta, outFull_Hashin.maxFI_total_mode);
fprintf("  Total FPF load factor LF = %.3f\n", outFull_Hashin.LF_total);
fprintf("  F_max (Hashin total FPF) = %.3f N (%.3f kN)\n", outFull_Hashin.F_max_total, outFull_Hashin.F_max_total/1000);

fprintf("\nHASHIN FIBRE-TENSION-ONLY FPF (FULL case):\n");
fprintf("  Max fibre-tension Hashin FI = %.4f at ply %d (theta=%.1f deg), mode = %s\n", ...
    outFull_Hashin.maxFI_fiberT, outFull_Hashin.maxFI_fiberT_ply, outFull_Hashin.maxFI_fiberT_theta, outFull_Hashin.maxFI_fiberT_mode);
fprintf("  Fibre-tension-only FPF load factor LF = %.3f\n", outFull_Hashin.LF_fiberT);
fprintf("  F_max (Hashin fibre-tension-only FPF) = %.3f N (%.3f kN)\n", ...
    outFull_Hashin.F_max_fiberT, outFull_Hashin.F_max_fiberT/1000);

fprintf("\nHASHIN TOTAL FPF (REDUCED case):\n");
fprintf("  Ex_* = %.3f MPa (%.3f GPa)\n", outRed_Hashin.Ex_lam, outRed_Hashin.Ex_lam/1000);
fprintf("  Max Hashin total FI = %.4f at ply %d (theta=%.1f deg), mode = %s\n", ...
    outRed_Hashin.maxFI_total, outRed_Hashin.maxFI_total_ply, outRed_Hashin.maxFI_total_theta, outRed_Hashin.maxFI_total_mode);
fprintf("  Total FPF load factor LF = %.3f\n", outRed_Hashin.LF_total);
fprintf("  F_max (Hashin total FPF) = %.3f N (%.3f kN)\n", outRed_Hashin.F_max_total, outRed_Hashin.F_max_total/1000);

fprintf("\nHASHIN FIBRE-TENSION-ONLY FPF (REDUCED case):\n");
fprintf("  Max fibre-tension Hashin FI = %.4f at ply %d (theta=%.1f deg), mode = %s\n", ...
    outRed_Hashin.maxFI_fiberT, outRed_Hashin.maxFI_fiberT_ply, outRed_Hashin.maxFI_fiberT_theta, outRed_Hashin.maxFI_fiberT_mode);
fprintf("  Fibre-tension-only FPF load factor LF = %.3f\n", outRed_Hashin.LF_fiberT);
fprintf("  F_max (Hashin fibre-tension-only FPF) = %.3f N (%.3f kN)\n", ...
    outRed_Hashin.F_max_fiberT, outRed_Hashin.F_max_fiberT/1000);

fprintf("\nO'Brien:\n");
fprintf("  Interfaces assumed = %d\n", nInterfaces);
fprintf("  G (one interface) = %.6f N/mm  (= %.1f J/m^2)\n", G_oneInterface, 1000*G_oneInterface);
fprintf("  G (total)         = %.6f N/mm  (= %.1f J/m^2)\n", G_total, 1000*G_total);

disp(" ");
disp("===== FULL PLY TABLE (original fiber-tension-only) =====");
disp(outFull.T);

disp(" ");
disp("===== REDUCED PLY TABLE (original) =====");
disp(outRed.T);

disp(" ");
disp("===== FULL PLY TABLE (Hashin: total + fibre-tension-only) =====");
disp(outFull_Hashin.T);

disp(" ");
disp("===== REDUCED PLY TABLE (Hashin: total + fibre-tension-only) =====");
disp(outRed_Hashin.T);

%% =========================
% ORIGINAL FIBER-TENSION-ONLY FOR ALL 4 ARCHITECTURES
% =========================
disp(" ");
disp("========== ORIGINAL CLT PEAK LOAD / PEAK STRESS FOR ALL 4 ARCHITECTURES ==========");

fullCaseNames = {'QI_FULL','DD_FULL','QI_BLOCKED_FULL','DD_BLOCKED_FULL'};

Arch = strings(numel(fullCaseNames),1);
PeakLoad_N = NaN(numel(fullCaseNames),1);
PeakLoad_kN = NaN(numel(fullCaseNames),1);
PeakStress_MPa = NaN(numel(fullCaseNames),1);
PeakStress_GPa = NaN(numel(fullCaseNames),1);
Ex_lam_MPa = NaN(numel(fullCaseNames),1);
CriticalPly = NaN(numel(fullCaseNames),1);
CriticalAngle_deg = NaN(numel(fullCaseNames),1);
MaxFI = NaN(numel(fullCaseNames),1);

for i = 1:numel(fullCaseNames)
    idx = getCaseIdx(cases, fullCaseNames{i});
    c = cases(idx);

    tmp = run_CLT_tensionOnly(c.ABD, c.theta, c.t, c.inactive, ...
                              E1, E2, G12, nu12, Xt, b, 1, 1.0, NaN);

    sigma_peak = 1.0 * tmp.LF;
    F_peak = tmp.F_max;

    Arch(i) = string(fullCaseNames{i});
    PeakLoad_N(i) = F_peak;
    PeakLoad_kN(i) = F_peak / 1000;
    PeakStress_MPa(i) = sigma_peak;
    PeakStress_GPa(i) = sigma_peak / 1000;
    Ex_lam_MPa(i) = tmp.Ex_lam;
    CriticalPly(i) = tmp.maxFI_ply;
    CriticalAngle_deg(i) = tmp.maxFI_theta;
    MaxFI(i) = tmp.maxFI;
end

Results4_Original = table(Arch, PeakLoad_N, PeakLoad_kN, PeakStress_MPa, PeakStress_GPa, ...
                          Ex_lam_MPa, CriticalPly, CriticalAngle_deg, MaxFI);
disp(Results4_Original);

%% =========================
% HASHIN TOTAL + FIBRE-TENSION-ONLY FOR ALL 4 ARCHITECTURES
% =========================
disp(" ");
disp("========== HASHIN TOTAL + FIBRE-TENSION-ONLY FOR ALL 4 ARCHITECTURES ==========");

ArchH = strings(numel(fullCaseNames),1);

PeakLoadH_total_N = NaN(numel(fullCaseNames),1);
PeakLoadH_total_kN = NaN(numel(fullCaseNames),1);
PeakStressH_total_MPa = NaN(numel(fullCaseNames),1);
CriticalPlyH_total = NaN(numel(fullCaseNames),1);
CriticalAngleH_total_deg = NaN(numel(fullCaseNames),1);
MaxFIH_total = NaN(numel(fullCaseNames),1);
ModeH_total = strings(numel(fullCaseNames),1);

PeakLoadH_fiberT_N = NaN(numel(fullCaseNames),1);
PeakLoadH_fiberT_kN = NaN(numel(fullCaseNames),1);
PeakStressH_fiberT_MPa = NaN(numel(fullCaseNames),1);
CriticalPlyH_fiberT = NaN(numel(fullCaseNames),1);
CriticalAngleH_fiberT_deg = NaN(numel(fullCaseNames),1);
MaxFIH_fiberT = NaN(numel(fullCaseNames),1);
ModeH_fiberT = strings(numel(fullCaseNames),1);

ExH_lam_MPa = NaN(numel(fullCaseNames),1);

for i = 1:numel(fullCaseNames)
    idx = getCaseIdx(cases, fullCaseNames{i});
    c = cases(idx);

    tmpH = run_CLT_HashinFPF(c.ABD, c.theta, c.t, c.inactive, ...
                             E1, E2, G12, nu12, Xt, Xc, Yt, Yc, S, b, 1, 1.0, NaN);

    [maxFft, idxFft] = max(tmpH.T.F_ft, [], 'omitnan');
    sigma_fiberT_direct = 1/sqrt(maxFft);

    fprintf('\n%s\n', fullCaseNames{i});
    fprintf('Direct from F_ft: sigma = %.2f MPa\n', sigma_fiberT_direct);
    fprintf('ply = %d, theta = %.1f\n', tmpH.T.ply(idxFft), tmpH.T.theta(idxFft));
    fprintf('s1 = %.4f, t12 = %.4f, F_ft = %.8e\n', ...
        tmpH.T.s1(idxFft), tmpH.T.t12(idxFft), tmpH.T.F_ft(idxFft));

    ArchH(i) = string(fullCaseNames{i});
    ExH_lam_MPa(i) = tmpH.Ex_lam;

    PeakLoadH_total_N(i) = tmpH.F_max_total;
    PeakLoadH_total_kN(i) = tmpH.F_max_total / 1000;
    PeakStressH_total_MPa(i) = tmpH.LF_total;
    CriticalPlyH_total(i) = tmpH.maxFI_total_ply;
    CriticalAngleH_total_deg(i) = tmpH.maxFI_total_theta;
    MaxFIH_total(i) = tmpH.maxFI_total;
    ModeH_total(i) = tmpH.maxFI_total_mode;

    PeakLoadH_fiberT_N(i) = tmpH.F_max_fiberT;
    PeakLoadH_fiberT_kN(i) = tmpH.F_max_fiberT / 1000;
    PeakStressH_fiberT_MPa(i) = tmpH.LF_fiberT;
    CriticalPlyH_fiberT(i) = tmpH.maxFI_fiberT_ply;
    CriticalAngleH_fiberT_deg(i) = tmpH.maxFI_fiberT_theta;
    MaxFIH_fiberT(i) = tmpH.maxFI_fiberT;
    ModeH_fiberT(i) = tmpH.maxFI_fiberT_mode;
end

Results4_Hashin = table(ArchH, ExH_lam_MPa, ...
    PeakStressH_total_MPa, PeakLoadH_total_N, PeakLoadH_total_kN, ...
    CriticalPlyH_total, CriticalAngleH_total_deg, MaxFIH_total, ModeH_total, ...
    PeakStressH_fiberT_MPa, PeakLoadH_fiberT_N, PeakLoadH_fiberT_kN, ...
    CriticalPlyH_fiberT, CriticalAngleH_fiberT_deg, MaxFIH_fiberT, ModeH_fiberT);

disp(Results4_Hashin);

%% =========================
% LOCAL FIBRE STRAIN e1 AT EXPERIMENTAL FAILURE ex
% Uses measured global ex and CLT-predicted ey, gxy
% =========================
disp(" ");
disp("========== LOCAL FIBRE STRAIN e1 AT EXPERIMENTAL FAILURE ex ==========");

ArchE1 = strings(numel(fullCaseNames),1);
ExpEx_pct = NaN(numel(fullCaseNames),1);
CLT_Ey_pct = NaN(numel(fullCaseNames),1);
CLT_Gxy_pct = NaN(numel(fullCaseNames),1);
MaxE1_pct = NaN(numel(fullCaseNames),1);
CriticalPlyE1 = NaN(numel(fullCaseNames),1);
CriticalAngleE1_deg = NaN(numel(fullCaseNames),1);

for i = 1:numel(fullCaseNames)
    idx = getCaseIdx(cases, fullCaseNames{i});
    c = cases(idx);

    ex_fail_pct = expExFail_pct.(fullCaseNames{i});

    tmpE1 = run_CLT_expE1_from_ex(c.ABD, c.theta, c.t, c.inactive, ...
                                  E1, E2, G12, nu12, ex_fail_pct);

    ArchE1(i) = string(fullCaseNames{i});
    ExpEx_pct(i) = ex_fail_pct;
    CLT_Ey_pct(i) = 100 * tmpE1.eps0(2);
    CLT_Gxy_pct(i) = 100 * tmpE1.eps0(3);
    MaxE1_pct(i) = 100 * tmpE1.max_e1;
    CriticalPlyE1(i) = tmpE1.max_e1_ply;
    CriticalAngleE1_deg(i) = tmpE1.max_e1_theta;
end

Results4_E1 = table(ArchE1, ExpEx_pct, CLT_Ey_pct, CLT_Gxy_pct, ...
                    MaxE1_pct, CriticalPlyE1, CriticalAngleE1_deg, ...
    'VariableNames', {'Architecture','Exp_ex_fail_percent','CLT_ey_percent', ...
                      'CLT_gxy_percent','Critical_e1_percent', ...
                      'CriticalPly','CriticalAngle_deg'});

disp(Results4_E1);

%% =========================
% EXPORT RESULTS TO EXCEL
% =========================
% Timestamped so repeat runs do not overwrite each other. Earlier runs from the
% project are kept in archive/solver-output/; the reported run is promoted to
% results/tables/clt_hashin_obrien_results.xlsx.
exportDir = fullfile(repo_root(), 'results', 'tables');
if ~isfolder(exportDir)
    mkdir(exportDir);
end
exportFile = fullfile(exportDir, ...
    sprintf('CLT_Hashin_OBrien_Results_%s.xlsx', datestr(now,'yyyymmdd_HHMMSS')));

% -------------------------
% Selected case summary
% -------------------------
SelectedSummary = table( ...
    string(fullName), string(redName), ...
    sigma, T, b, ...
    outFull.Ex_lam, outRed.Ex_lam, ...
    outFull.maxFI, outFull.maxFI_ply, outFull.maxFI_theta, outFull.F_max, ...
    outFull_Hashin.maxFI_total, outFull_Hashin.maxFI_total_ply, outFull_Hashin.maxFI_total_theta, string(outFull_Hashin.maxFI_total_mode), outFull_Hashin.F_max_total, ...
    outFull_Hashin.maxFI_fiberT, outFull_Hashin.maxFI_fiberT_ply, outFull_Hashin.maxFI_fiberT_theta, string(outFull_Hashin.maxFI_fiberT_mode), outFull_Hashin.F_max_fiberT, ...
    G_oneInterface, G_total, ...
    'VariableNames', { ...
    'SelectedFullCase','SelectedReducedCase', ...
    'AppliedSigma_MPa','Thickness_mm','Width_mm', ...
    'ExFull_MPa','ExReduced_MPa', ...
    'Orig_MaxFI','Orig_CriticalPly','Orig_CriticalAngle_deg','Orig_Fmax_N', ...
    'HashinTotal_MaxFI','HashinTotal_CriticalPly','HashinTotal_CriticalAngle_deg','HashinTotal_Mode','HashinTotal_Fmax_N', ...
    'HashinFiberT_MaxFI','HashinFiberT_CriticalPly','HashinFiberT_CriticalAngle_deg','HashinFiberT_Mode','HashinFiberT_Fmax_N', ...
    'OBrien_G_oneInterface_N_per_mm','OBrien_G_total_N_per_mm'} );

writetable(SelectedSummary, exportFile, 'Sheet', 'Selected_Summary');

% -------------------------
% Main result tables
% -------------------------
writetable(Results4_Original, exportFile, 'Sheet', 'All4_Original');
writetable(Results4_Hashin,  exportFile, 'Sheet', 'All4_Hashin');
writetable(Results4_E1,      exportFile, 'Sheet', 'All4_E1');

% -------------------------
% Selected case ply tables
% -------------------------
writetable(outFull.T,         exportFile, 'Sheet', 'Sel_FULL_Original');
writetable(outRed.T,          exportFile, 'Sheet', 'Sel_RED_Original');
writetable(outFull_Hashin.T,  exportFile, 'Sheet', 'Sel_FULL_Hashin');
writetable(outRed_Hashin.T,   exportFile, 'Sheet', 'Sel_RED_Hashin');

% -------------------------
% Layup definitions
% -------------------------
LayupTable = table( ...
    ["QI_FULL"; "DD_FULL"; "QI_BLOCKED_FULL"; "DD_BLOCKED_FULL"], ...
    [string(mat2str(theta_QI_full)); ...
     string(mat2str(theta_DD_full)); ...
     string(mat2str(theta_QI_blocked)); ...
     string(mat2str(theta_DD_blocked))], ...
    'VariableNames', {'CaseName','Angles_deg'} );
writetable(LayupTable, exportFile, 'Sheet', 'Layups');

% -------------------------
% Export ply-by-ply Hashin tables for all 4 FULL architectures
% -------------------------
for i = 1:numel(fullCaseNames)
    idx = getCaseIdx(cases, fullCaseNames{i});
    c = cases(idx);

    tmpOrig = run_CLT_tensionOnly(c.ABD, c.theta, c.t, c.inactive, ...
        E1, E2, G12, nu12, Xt, b, 1, 1.0, NaN);

    tmpHash = run_CLT_HashinFPF(c.ABD, c.theta, c.t, c.inactive, ...
        E1, E2, G12, nu12, Xt, Xc, Yt, Yc, S, b, 1, 1.0, NaN);

    tmpE1 = run_CLT_expE1_from_ex(c.ABD, c.theta, c.t, c.inactive, ...
        E1, E2, G12, nu12, expExFail_pct.(fullCaseNames{i}));

    baseName = char(fullCaseNames{i});

    % Excel sheet names must be <= 31 chars
    sheetOrig = [baseName '_O'];
    sheetHash = [baseName '_H'];
    sheetE1   = [baseName '_E1'];

    if strlength(string(sheetOrig)) > 31
        sheetOrig = extractBefore(string(sheetOrig), 32);
    end
    if strlength(string(sheetHash)) > 31
        sheetHash = extractBefore(string(sheetHash), 32);
    end
    if strlength(string(sheetE1)) > 31
        sheetE1 = extractBefore(string(sheetE1), 32);
    end

    writetable(tmpOrig.T, exportFile, 'Sheet', char(sheetOrig));
    writetable(tmpHash.T, exportFile, 'Sheet', char(sheetHash));
    writetable(tmpE1.T,   exportFile, 'Sheet', char(sheetE1));
end

fprintf('\nResults exported to Excel file:\n%s\n', exportFile);

%% ========================================================================
%                              FUNCTIONS
% ========================================================================

function idx = getCaseIdx(cases, nameChar)
    names = {cases.name};
    idx = find(strcmp(names, nameChar), 1);
end

function inactive = inactive_first_last_1(theta_k)
    n = numel(theta_k);
    assert(n >= 2, "Need at least 2 plies to remove first/last 1.");
    inactive = false(n,1);
    inactive(1)   = true;
    inactive(end) = true;
end

function inactive = inactive_first_last_4(theta_k)
    n = numel(theta_k);
    assert(n >= 8, "Need at least 8 plies to remove first/last 4.");
    inactive = false(n,1);
    inactive(1:4) = true;
    inactive(end-3:end) = true;
end

function ABD = build_ABD_constantT(theta_k, t_k, inactive, E1, E2, G12, nu12)
    theta_k  = theta_k(:);
    t_k      = t_k(:);
    inactive = inactive(:);

    Q = Q_reduced(E1,E2,G12,nu12);
    [z_int, ~, ~] = thickness_coords(t_k);

    A = zeros(3); B = zeros(3); D = zeros(3);

    for k = 1:numel(theta_k)
        z0 = z_int(k);
        z1 = z_int(k+1);

        if inactive(k)
            Qb = zeros(3);
        else
            Qb = Qbar_from_Q(Q, theta_k(k));
        end

        A = A + Qb * (z1 - z0);
        B = B + 0.5 * Qb * (z1^2 - z0^2);
        D = D + (1/3) * Qb * (z1^3 - z0^3);
    end

    ABD = [A B; B D];
end

function out = run_CLT_tensionOnly(ABD, theta_k, t_k, inactive, E1, E2, G12, nu12, Xt, b, modeLoad, sigma_x_in, F_in)
    theta_k  = theta_k(:);
    t_k      = t_k(:);
    inactive = inactive(:);
    n        = numel(theta_k);

    [~, zmid, h] = thickness_coords(t_k);

    if modeLoad == 1
        sigma_x = sigma_x_in;
        Nx = sigma_x * h;
        F  = Nx * b;
    else
        F = F_in;
        Nx = F / b;
        sigma_x = Nx / h;
    end

    Nvec = [Nx; 0; 0];
    Mvec = [0; 0; 0];

    sol   = ABD \ [Nvec; Mvec];
    eps0  = sol(1:3);
    kappa = sol(4:6);

    Ex_lam = sigma_x / eps0(1);

    Q = Q_reduced(E1,E2,G12,nu12);

    ply   = (1:n).';
    theta = theta_k;
    zmid  = zmid(:);

    sx = zeros(n,1); sy = zeros(n,1); txy = zeros(n,1);
    s1 = zeros(n,1); s2 = zeros(n,1); t12 = zeros(n,1);

    FI = nan(n,1);
    status = strings(n,1);

    for k = 1:n
        th = theta_k(k);
        z  = zmid(k);

        eps_xy = eps0 + z*kappa;

        Qb = Qbar_from_Q(Q, th);
        sig_xy = Qb * eps_xy;
        sig_12 = sigma_xy_to_sigma_12(sig_xy, th);

        sx(k)=sig_xy(1); sy(k)=sig_xy(2); txy(k)=sig_xy(3);
        s1(k)=sig_12(1); s2(k)=sig_12(2); t12(k)=sig_12(3);

        if s1(k) > 0
            FI(k) = s1(k)/Xt;
            status(k) = "checked (s1>0)";
        elseif s1(k) == 0
            FI(k) = 0;
            status(k) = "checked (s1=0)";
        else
            status(k) = "NOT checked (compression)";
        end

        if inactive(k)
            status(k) = status(k) + " | inactive in ABD";
        end
    end

    T = table(ply,theta,zmid,sx,sy,txy,s1,s2,t12,FI,status);

    valid = ~isnan(FI);
    if any(valid)
        [maxFI, idxLocal] = max(FI(valid));
        idxAll = find(valid);
        idx = idxAll(idxLocal);

        LF = 1/maxFI;
        Nx_max = Nx * LF;
        F_max  = Nx_max * b;

        maxFI_ply   = ply(idx);
        maxFI_theta = theta(idx);
    else
        maxFI = NaN; LF = NaN; Nx_max = NaN; F_max = NaN;
        maxFI_ply = NaN; maxFI_theta = NaN;
    end

    out = struct();
    out.h = h;
    out.sigma_x = sigma_x;
    out.Nx = Nx;
    out.F_applied = F;
    out.eps0 = eps0;
    out.kappa = kappa;
    out.Ex_lam = Ex_lam;
    out.T = T;
    out.maxFI = maxFI;
    out.maxFI_ply = maxFI_ply;
    out.maxFI_theta = maxFI_theta;
    out.LF = LF;
    out.Nx_max = Nx_max;
    out.F_max = F_max;
end

function out = run_CLT_HashinFPF(ABD, theta_k, t_k, inactive, E1, E2, G12, nu12, Xt, Xc, Yt, Yc, S, b, modeLoad, sigma_x_in, F_in)

    theta_k  = theta_k(:);
    t_k      = t_k(:);
    inactive = inactive(:);
    n        = numel(theta_k);

    [~, zmid, h] = thickness_coords(t_k);

    if modeLoad == 1
        sigma_x = sigma_x_in;
        Nx = sigma_x * h;
        F  = Nx * b;
    else
        F = F_in;
        Nx = F / b;
        sigma_x = Nx / h;
    end

    Nvec = [Nx; 0; 0];
    Mvec = [0; 0; 0];

    sol   = ABD \ [Nvec; Mvec];
    eps0  = sol(1:3);
    kappa = sol(4:6);

    Ex_lam = sigma_x / eps0(1);

    Q = Q_reduced(E1,E2,G12,nu12);

    ply   = (1:n).';
    theta = theta_k;
    zmid  = zmid(:);

    sx = zeros(n,1); sy = zeros(n,1); txy = zeros(n,1);
    s1 = zeros(n,1); s2 = zeros(n,1); t12 = zeros(n,1);

    FI_total   = nan(n,1);
    modeTotal  = strings(n,1);

    F_ft = nan(n,1);
    F_fc = nan(n,1);
    F_mt = nan(n,1);
    F_mc = nan(n,1);

    FI_fiberT   = nan(n,1);
    modeFiberT  = strings(n,1);

    status = strings(n,1);

    for k = 1:n
        th = theta_k(k);
        z  = zmid(k);

        eps_xy = eps0 + z*kappa;

        Qb = Qbar_from_Q(Q, th);
        sig_xy = Qb * eps_xy;
        sig_12 = sigma_xy_to_sigma_12(sig_xy, th);

        sx(k)=sig_xy(1); sy(k)=sig_xy(2); txy(k)=sig_xy(3);
        s1(k)=sig_12(1); s2(k)=sig_12(2); t12(k)=sig_12(3);

        [FI_total(k), modeTotal(k), F_ft(k), F_fc(k), F_mt(k), F_mc(k)] = ...
            hashin2D_planeStress(s1(k), s2(k), t12(k), Xt, Xc, Yt, Yc, S);

        % Fibre-tension only
        FI_fiberT(k) = F_ft(k);
        if ~isnan(FI_fiberT(k))
            modeFiberT(k) = "Fiber Tension";
        else
            modeFiberT(k) = "";
        end

        status(k) = "Hashin checked";

        if inactive(k)
            status(k) = status(k) + " | inactive in ABD";
        end
    end

    T = table(ply,theta,zmid,sx,sy,txy,s1,s2,t12, ...
              F_ft,F_fc,F_mt,F_mc,FI_total,modeTotal,FI_fiberT,modeFiberT,status);

    % ===== TOTAL HASHIN FPF =====
    validTotal = ~isnan(FI_total);
    if any(validTotal)
        [maxFI_total, idxLocalT] = max(FI_total(validTotal));
        idxAllT = find(validTotal);
        idxT = idxAllT(idxLocalT);

        LF_total = 1/sqrt(maxFI_total);
        Nx_max_total = Nx * LF_total;
        F_max_total  = Nx_max_total * b;

        maxFI_total_ply   = ply(idxT);
        maxFI_total_theta = theta(idxT);
        maxFI_total_mode  = modeTotal(idxT);
    else
        maxFI_total = NaN; LF_total = NaN; Nx_max_total = NaN; F_max_total = NaN;
        maxFI_total_ply = NaN; maxFI_total_theta = NaN; maxFI_total_mode = "";
    end

    % ===== FIBRE-TENSION-ONLY HASHIN FPF =====
    validFiberT = ~isnan(FI_fiberT);
    if any(validFiberT)
        [maxFI_fiberT, idxLocalF] = max(FI_fiberT(validFiberT));
        idxAllF = find(validFiberT);
        idxF = idxAllF(idxLocalF);

        LF_fiberT = 1/sqrt(maxFI_fiberT);
        Nx_max_fiberT = Nx * LF_fiberT;
        F_max_fiberT  = Nx_max_fiberT * b;

        maxFI_fiberT_ply   = ply(idxF);
        maxFI_fiberT_theta = theta(idxF);
        maxFI_fiberT_mode  = modeFiberT(idxF);
    else
        maxFI_fiberT = NaN; LF_fiberT = NaN; Nx_max_fiberT = NaN; F_max_fiberT = NaN;
        maxFI_fiberT_ply = NaN; maxFI_fiberT_theta = NaN; maxFI_fiberT_mode = "";
    end

    out = struct();
    out.h = h;
    out.sigma_x = sigma_x;
    out.Nx = Nx;
    out.F_applied = F;
    out.eps0 = eps0;
    out.kappa = kappa;
    out.Ex_lam = Ex_lam;
    out.T = T;

    out.maxFI_total = maxFI_total;
    out.maxFI_total_ply = maxFI_total_ply;
    out.maxFI_total_theta = maxFI_total_theta;
    out.maxFI_total_mode = maxFI_total_mode;
    out.LF_total = LF_total;
    out.Nx_max_total = Nx_max_total;
    out.F_max_total = F_max_total;

    out.maxFI_fiberT = maxFI_fiberT;
    out.maxFI_fiberT_ply = maxFI_fiberT_ply;
    out.maxFI_fiberT_theta = maxFI_fiberT_theta;
    out.maxFI_fiberT_mode = maxFI_fiberT_mode;
    out.LF_fiberT = LF_fiberT;
    out.Nx_max_fiberT = Nx_max_fiberT;
    out.F_max_fiberT = F_max_fiberT;
end

function out = run_CLT_expE1_from_ex(ABD, theta_k, t_k, inactive, E1, E2, G12, nu12, ex_fail_pct)

    theta_k  = theta_k(:);
    t_k      = t_k(:);
    inactive = inactive(:);
    n        = numel(theta_k);

    [~, zmid, h] = thickness_coords(t_k);

    % Reference laminate stress
    sigma_x_ref = 1.0;          % MPa
    Nx_ref = sigma_x_ref * h;   % N/mm

    Nvec = [Nx_ref; 0; 0];
    Mvec = [0; 0; 0];

    sol_ref   = ABD \ [Nvec; Mvec];
    eps0_ref  = sol_ref(1:3);
    kappa_ref = sol_ref(4:6);

    ex_target = ex_fail_pct / 100;   % convert % -> strain

    % Scale full strain state so ex matches experiment
    scale = ex_target / eps0_ref(1);

    eps0  = eps0_ref  * scale;
    kappa = kappa_ref * scale;

    ex = zeros(n,1);
    ey = zeros(n,1);
    gxy = zeros(n,1);
    e1 = zeros(n,1);

    ply   = (1:n).';
    theta = theta_k;
    zmid  = zmid(:);

    for k = 1:n
        th = theta_k(k);
        z  = zmid(k);

        eps_xy = eps0 + z*kappa;
        eps_12 = strain_xy_to_strain_12(eps_xy, th);

        ex(k)  = eps_xy(1);
        ey(k)  = eps_xy(2);
        gxy(k) = eps_xy(3);
        e1(k)  = eps_12(1);
    end

    valid = ~inactive & ~isnan(e1);
    [max_e1, idxLocal] = max(e1(valid));
    idxAll = find(valid);
    idx = idxAll(idxLocal);

    T = table(ply, theta, zmid, 100*ex, 100*ey, 100*gxy, 100*e1, ...
        'VariableNames', {'ply','theta','zmid_mm','ex_percent','ey_percent','gxy_percent','e1_percent'});

    out = struct();
    out.h = h;
    out.eps0 = eps0;
    out.kappa = kappa;
    out.T = T;
    out.max_e1 = max_e1;
    out.max_e1_ply = ply(idx);
    out.max_e1_theta = theta(idx);
end

function [FI_total, modeTotal, F_ft, F_fc, F_mt, F_mc] = hashin2D_planeStress(s1, s2, t12, Xt, Xc, Yt, Yc, S)

    F_ft = NaN;
    F_fc = NaN;
    F_mt = NaN;
    F_mc = NaN;

    % Fiber modes
    if s1 >= 0
        F_ft = (s1/Xt)^2 + (t12/S)^2;
    else
        F_fc = (s1/Xc)^2;
    end

    % Matrix modes
    if s2 >= 0
        F_mt = (s2/Yt)^2 + (t12/S)^2;
    else
        F_mc = (s2/(2*S))^2 + (((Yc/(2*S))^2 - 1) * (s2/Yc)) + (t12/S)^2;
    end

    vals = [F_ft, F_fc, F_mt, F_mc];
    vals_for_max = vals;
    vals_for_max(isnan(vals_for_max)) = -Inf;

    [FI_total, idx] = max(vals_for_max);

    if isinf(FI_total) && FI_total < 0
        FI_total = NaN;
        modeTotal = "";
    else
        modes = {'Fiber Tension','Fiber Compression','Matrix Tension','Matrix Compression'};
        modeTotal = string(modes{idx});
    end
end

function Q = Q_reduced(E1, E2, G12, nu12)
    nu21 = nu12 * E2 / E1;
    denom = 1 - nu12*nu21;
    Q11 = E1/denom;
    Q22 = E2/denom;
    Q12 = nu12*E2/denom;
    Q66 = G12;
    Q = [Q11 Q12 0;
         Q12 Q22 0;
          0   0 Q66];
end

function Qb = Qbar_from_Q(Q, theta_deg)
    th = deg2rad(theta_deg);
    m = cos(th); n = sin(th);
    m2=m*m; n2=n*n; m4=m2*m2; n4=n2*n2;
    mn=m*n; m3n=m2*mn; mn3=n2*mn;

    Q11=Q(1,1); Q22=Q(2,2); Q12=Q(1,2); Q66=Q(3,3);

    Qb11 = Q11*m4 + 2*(Q12+2*Q66)*m2*n2 + Q22*n4;
    Qb22 = Q11*n4 + 2*(Q12+2*Q66)*m2*n2 + Q22*m4;
    Qb12 = (Q11+Q22-4*Q66)*m2*n2 + Q12*(m4+n4);
    Qb16 = (Q11 - Q12 - 2*Q66)*m3n - (Q22 - Q12 - 2*Q66)*mn3;
    Qb26 = (Q11 - Q12 - 2*Q66)*mn3 - (Q22 - Q12 - 2*Q66)*m3n;
    Qb66 = (Q11+Q22-2*Q12-2*Q66)*m2*n2 + Q66*(m4+n4);

    Qb = [Qb11 Qb12 Qb16;
          Qb12 Qb22 Qb26;
          Qb16 Qb26 Qb66];
end

function sig12 = sigma_xy_to_sigma_12(sigxy, theta_deg)
    sx = sigxy(1); sy = sigxy(2); txy = sigxy(3);
    th = deg2rad(theta_deg);
    m = cos(th); n = sin(th);
    m2 = m*m; n2 = n*n;

    s1  = m2*sx + n2*sy + 2*m*n*txy;
    s2  = n2*sx + m2*sy - 2*m*n*txy;
    t12 = -m*n*sx + m*n*sy + (m2 - n2)*txy;

    sig12 = [s1; s2; t12];
end

function eps12 = strain_xy_to_strain_12(eps_xy, theta_deg)
    ex  = eps_xy(1);
    ey  = eps_xy(2);
    gxy = eps_xy(3);   % engineering shear strain

    th = deg2rad(theta_deg);
    m = cos(th);
    n = sin(th);

    e1  = m^2*ex + n^2*ey + m*n*gxy;
    e2  = n^2*ex + m^2*ey - m*n*gxy;
    g12 = -2*m*n*(ex - ey) + (m^2 - n^2)*gxy;

    eps12 = [e1; e2; g12];
end

function [z_int, z_mid, h] = thickness_coords(t_k)
    h = sum(t_k);
    z_int = zeros(numel(t_k)+1,1);
    z_int(1) = -h/2;
    for i=1:numel(t_k)
        z_int(i+1) = z_int(i) + t_k(i);
    end
    z_mid = 0.5*(z_int(1:end-1) + z_int(2:end));
end