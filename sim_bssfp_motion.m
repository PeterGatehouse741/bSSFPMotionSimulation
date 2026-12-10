function out = sim_bssfp_motion(HARDW, AQ, SUBJ, SIM, pseq, vz)
% Bloch simulation of a bSSFP sequence with through-plane tissue motion.

T1 = SUBJ.T1/1000; % s
T2 = SUBJ.T2/1000; % s

% constants and grid
gamma = 42.577e6;           % Hz/T
twopiga = 2 * pi * gamma;   % rad/s/T
dt = HARDW.dt*1e-6;         % s
zfact = SIM.zfact;
dz = SIM.fullzrange / zfact;
z = -(SIM.fullzrange/2) + (dz/2) : dz : (SIM.fullzrange/2) - (dz/2);  % m
pts_per_ms = round(1000/HARDW.dt);

% initial magnetisation
MX = zeros(1, zfact);
MY = zeros(1, zfact);
MZ = ones(1, zfact);
M0 = 1.0;

% sequence in SI units
rfm = double(pseq(:,6)) .* 1e-6;     % T
rfp = double(pseq(:,7)) .* (pi/180); % rad
nc1 = double(pseq(:,5)) .* (pi/180); % rad
gz  = double(pseq(:,4)) .* 1e-3;     % T/m
total_pts = size(pseq, 1);

B1x = rfm .* cos(rfp + nc1);            % T
B1y = rfm .* round(sin(rfp + nc1),15);  % T

% TE positions
te_indices = find(pseq(:, 8) == 1);
if length(te_indices) < 2
    error('Not enough TE markers in pseq.');
end
sptte = te_indices(1);
tr_pts = AQ.TR/HARDW.dt;                      % time points per TR
trPerRR = round(SUBJ.RRintv / (AQ.TR/1000));  % TRs per heartbeat

% pre-allocate output arrays
profile_steps = floor(total_pts / pts_per_ms);
out.mz_profile = zeros(profile_steps, zfact);
out.mxy_profile = zeros(profile_steps, zfact);
out.mxy_signal = zeros(total_pts, 1);

total_te_points = floor((total_pts - sptte) / tr_pts) + 1;
out.mxyte_signal = zeros(total_te_points, 1);
out.mzte_surf = zeros(total_te_points, zfact);
out.mxyte_surf = zeros(total_te_points, zfact);
out.vel_overlay = zeros(total_te_points, 1);

% relaxation per time step
E1 = exp(-dt / T1);
E2 = exp(-dt / T2);

% counters
zerolim = 1e-12;
fzshift = 0.0;            % accumulated displacement (m)
zzshiftpre = int16(0);    % accumulated displacement (whole subslices)
mot_counter = 0;
prof_counter = 0;
vz_size = size(vz, 1);    % rows of the velocity curve (1 ms steps)
idx = 1;
te_idx = 1;

% mark the heartbeats without motion (SIM.No_MOTION_RRs)
prep_pts = tr_pts/2;                       % alpha/2 preparation
rr_pts = trPerRR * tr_pts;                 % time points per heartbeat
no_mot = false(total_pts,1);
for r = SIM.No_MOTION_RRs
    no_mot(prep_pts+(r-1)*rr_pts+1 : prep_pts+r*rr_pts) = true;
end

if ~SIM.ENABLE_MOTION
    vz = zeros(size(vz));
end

%% simulation loop
for spt = 1:total_pts
    % velocity sample from the time within the heartbeat. The RR is a whole number
    % of TRs, not always of ms, so counting samples would drift against the sequence
    vzpt = min(floor(mod(spt, rr_pts) / pts_per_ms) + 1, vz_size);

    % RF nutation and gradient dephasing: Rodrigues rotation (exact, conserves |M|)
    B1mag = realsqrt(B1x(spt)^2 + B1y(spt)^2);
    Bz_eff = gz(spt) .* z;
    B_eff_mag = realsqrt(B1mag^2 + Bz_eff.^2);

    if B_eff_mag(1) > zerolim   % skip when there is no RF and no gradient
        active = B_eff_mag > zerolim;

        nx = zeros(1, zfact);
        ny = zeros(1, zfact);
        nz = zeros(1, zfact);
        dtheta = zeros(1, zfact);

        dtheta(active) = -twopiga .* B_eff_mag(active) .* dt;
        nx(active) = B1x(spt) ./ B_eff_mag(active);
        ny(active) = B1y(spt) ./ B_eff_mag(active);
        nz(active) = Bz_eff(active) ./ B_eff_mag(active);

        cd_ = cos(dtheta);
        sd_ = sin(dtheta);
        ndotM = nx .* MX + ny .* MY + nz .* MZ;

        new_MX = MX.*cd_ + (ny.*MZ - nz.*MY).*sd_ + nx.*ndotM.*(1-cd_);
        new_MY = MY.*cd_ + (nz.*MX - nx.*MZ).*sd_ + ny.*ndotM.*(1-cd_);
        new_MZ = MZ.*cd_ + (nx.*MY - ny.*MX).*sd_ + nz.*ndotM.*(1-cd_);

        MX = new_MX; MY = new_MY; MZ = new_MZ;
    end

    % T2 decay
    [MXYP, MXYR] = cart2pol(MX, MY);
    MXYR = MXYR .* E2;
    [MXX, MY] = pol2cart(MXYP, MXYR);
    MX = round(MXX,15);

    % T1 recovery
    MZ = MZ .* E1 + M0 * (1 - E1);

    % tissue motion: update every SIM.mot_steps steps (10 x 10 us = 0.1 ms)
    if SIM.ENABLE_MOTION
        mot_counter = mot_counter + 1;
        if mot_counter == SIM.mot_steps
            mot_counter = 0;
            if no_mot(spt)
                curr_vel = 0;
            else
                curr_vel = vz(vzpt, SIM.VZ_COL);
            end
            fzshift = fzshift + (curr_vel/1000) * (SIM.mot_steps*dt);  % m
            zzshiftnow = int16(fzshift / dz);
            dmz = zzshiftnow - zzshiftpre;

            if abs(dmz) > 1
                warning('Shift of more than one subslice at spt=%d: check velocity and dz.', spt);
                dmz = sign(dmz);
            end

            if dmz == 1
                MX(2:zfact) = MX(1:zfact-1);
                MY(2:zfact) = MY(1:zfact-1);
                MZ(2:zfact) = MZ(1:zfact-1);
            end
            if dmz == -1
                MX(1:zfact-1) = MX(2:zfact);
                MY(1:zfact-1) = MY(2:zfact);
                MZ(1:zfact-1) = MZ(2:zfact);
            end
            zzshiftpre = zzshiftnow;
        end
    end

    % save slice profiles every 1 ms
    prof_counter = prof_counter + 1;
    if prof_counter == pts_per_ms
        prof_counter = 0;
        out.mz_profile(idx, :) = MZ;
        out.mxy_profile(idx, :) = realsqrt(MX.^2 + MY.^2);
        idx = idx + 1;
    end

    % total transverse signal
    out.mxy_signal(spt) = realsqrt(sum(MX)^2 + sum(MY)^2);

    % save data at TE
    if pseq(spt, 8) == 1 && te_idx <= total_te_points
        out.mxyte_signal(te_idx) = out.mxy_signal(spt);
        out.mzte_surf(te_idx, :) = MZ;
        out.mxyte_surf(te_idx, :) = realsqrt(MX.^2 + MY.^2);
        if ~no_mot(spt)
            out.vel_overlay(te_idx) = vz(vzpt, SIM.VZ_COL);
        end
        te_idx = te_idx + 1;
    end

    % progress
    progrss=round(spt*100/total_pts);
    if (spt==1)
        doneoneprint=0;
    end
    if (mod (progrss,10) == 0)
        if (doneoneprint==0)
            fprintf('%s: %.0f%% finished\n', SIM.label, progrss);
            doneoneprint=1;
        end
    else
        doneoneprint=0;
    end
end

end
