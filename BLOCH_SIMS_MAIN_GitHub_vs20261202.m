%%% BLOCH SIMS MAIN (2026)

clearvars, close all

%% code folder
codeDir = fileparts(mfilename('fullpath'));
addpath(codeDir)

%% INPUT %%
% the input files are in the same folder as the code
dataDir = codeDir;

pseq_files = {'pseq_1.mat', 'pseq_2.mat', 'pseq_3.mat'};
seq_names  = {'3D 20 mm', '3D 10 mm', '2D 8 mm'}; % same order as pseq_files
vel_file   = 'velocity.mat';

% tissue
SUBJ.T1 = 1000;    % ms
SUBJ.T2 = 48;      % ms

% simulation settings
SIM.mot_steps = 10; % update tissue position every 10 time steps (= 0.1 ms)
SIM.ENABLE_MOTION = true; % false = static tissue
SIM.No_MOTION_RRs = [];   % heartbeats without motion: [1 2]; [] if not used

% slice direction (z) grid
SIM.fullzrange = 0.060; % m, simulated range centred on the slice
SIM.zfact = 2399;       % number of subslices (0.060 m and 2399 => 0.025 mm; 1200 = centre)

HARDW.dt = 10; % us, time step of pseq

%% LOAD VELOCITY %%
% vz = processed mid short axis velocity (mm/s, 1 ms steps), one curve per sequence
V = load_input(fullfile(dataDir, vel_file), {'vz', 'RRintv'});
assert(numel(V.vz) == numel(pseq_files), 'velocity.mat needs one curve per sequence.')

%% RUN BLOCH SIMS, one per pulse sequence %%
for k = 1:numel(pseq_files)
    P = load_input(fullfile(dataDir, pseq_files{k}), {'pseq'});

    % TR = spacing of the echo time markers in pseq
    te_idx = find(P.pseq(:,8) == 1);
    assert(numel(te_idx) >= 2 && all(diff(te_idx) == te_idx(2)-te_idx(1)), ...
        'pseq needs at least two equally spaced TE markers in column 8.')
    tr_pts = te_idx(2) - te_idx(1);          % time points per TR
    AQ.TR = tr_pts * HARDW.dt;               % us

    % RR interval, rounded to a whole number of TRs
    trPerRR = round(V.RRintv / (AQ.TR/1000));
    SUBJ.RRintv = AQ.TR/1000 * trPerRR;      % ms

    % number of heartbeats in pseq (after the preparation of TR/2)
    SIM.nrRRs = floor((size(P.pseq,1) - tr_pts/2) / (trPerRR*tr_pts));
    assert(SIM.nrRRs >= 1, 'pseq is shorter than one heartbeat.')

    vz = V.vz{k};      %velocity curve that belongs to this sequence
    assert(size(vz,1) == ceil(SUBJ.RRintv), 'Velocity curve of %s does not match the RR interval.', seq_names{k})

    SIM.VZ_COL = 1;    % each curve is a single column
    SIM.label = sprintf('%s (%d of %d)', seq_names{k}, k, numel(pseq_files));
    out = sim_bssfp_motion(HARDW, AQ, SUBJ, SIM, P.pseq, vz);

    % keep the last heartbeat
    lastRR = (SIM.nrRRs-1)*trPerRR + (1:trPerRR);
    R(k).name = seq_names{k};
    R(k).mz = out.mzte_surf(lastRR,:);   % [TR x subslice]
    R(k).mxy = out.mxyte_surf(lastRR,:); % [TR x subslice]
    clear out
end

%% FIGURES %%
[figs, names] = plot_surfaces(R, SIM);
for i = 1:numel(figs)
    savefig(figs(i), fullfile(dataDir, [names{i} '.fig'])) % saved in dataDir
end

%% ------------------------------------------------------------------------
function S = load_input(file, names)
% load a .mat file and check that it has the expected variables
assert(isfile(file), 'Input file "%s" not found. See README.md.', file)
S = load(file);
missing = setdiff(names, fieldnames(S));
assert(isempty(missing), 'Variable "%s" is missing in "%s".', strjoin(missing, '", "'), file)
end
