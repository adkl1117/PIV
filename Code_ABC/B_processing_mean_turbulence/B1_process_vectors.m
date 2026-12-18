% B1  Displacement -> velocity, outlier removal, time-averaged statistics
%     Member B, report chapter 3 "Data evaluation" and chapter 4 (mean field, Reynolds stresses, TKE).
%   u = dispX * M / dt with the adopted calibration (A1, piv_cfg).
%   The delivered data are already processed (Help.txt): background subtraction, multi-pass
%   interrogation 64 -> 32 px with peak-height validation, median filter, no substitution.
%   On top of that, two tests (removed vectors are not replaced):
%   (1) physical range limit |disp| > 8 px (a quarter of the 32 px window): 8 px = 0.23 m/s
%       = 4.2 u_b, far above any velocity in this wake, so such vectors are wrong correlation
%       peaks. Flags only 0.002 % of the vectors, but without it single grid points show
%       spikes of up to +15 % in <u'u'> (x/D = 1.5);
%   (2) universal outlier detection of Westerweel & Scarano (2005, Exp. Fluids 39:1096-1100):
%       normalised median test on the 3x3 neighbourhood, threshold 2, eps = 0.1 px, applied
%       where at least 3 of the 8 neighbours are valid.
%   Mean field, L_r and the 99th percentiles of the stresses change by <= 2 % between no extra
%   test and these two (check of 18 Dec 2026, compare_filters2.m).
%   Statistics only where at least 50 % of the samples are valid (our choice).
%   Coordinates: x/D, y/D with the origin at the cylinder centre. Rows of all fields run
%   from top to bottom (y decreasing), as in the dataset; figures flip them.
% Reads   Data/PIV_Data_Cyl.mat
% Writes  B/B_stats.mat (U, V, uu, vv, uv, vorticity, in-plane k, valid fraction, masks)
%         B/B_velocity.mat (u, v for all 4069 fields, m/s)
clear; close all;
addpath(fullfile(fileparts(mfilename('fullpath')),'..','common'));
c = piv_cfg(); root = c.data; res = c.B;
% ---- calibration (A1, ring-peak circle fit on the calibration image) ----
D_mm = c.D_mm; Dpx = c.Dpx; xc_px = c.xc_px; yc_row = c.yc_row;
mag = c.mag;                         % m/px
D = c.D;
nu = c.nu; rho = c.rho;
P = load([root 'Data/PIV_Data_Cyl.mat']); P = P.pivdata;
dt = P.dt; cam = P.cam;
yc_up = cam(1) - yc_row;             % pixY axis points up
X = (P.pixX - xc_px)*mag/D;  Y = (P.pixY - yc_up)*mag/D;   % x/D, y/D, origin at cylinder centre
dx = P.dispX; dy = P.dispY; [ny,nx,nt] = size(dx);
nan0 = isnan(dx) | isnan(dy);
% sanity: mask centroid vs cylinder centre
nf = mean(nan0,3); m = nf>0.95 & hypot(X,Y)<0.6;
fprintf('NaN-core centroid: x/D=%.3f y/D=%.3f (should be ~0)\n', mean(X(m)), mean(Y(m)));
% ---- masks ----
R = hypot(X,Y);
mask_cyl = R <= 0.5 + 0.5*16*mag/D;                       % cylinder + half vector spacing
% ---- (1) physical range limit: |disp| > 8 px ----
bad = hypot(dx,dy) > 8;
nb1 = nnz(bad & ~nan0);
dx(bad)=NaN; dy(bad)=NaN;
% ---- (2) universal outlier detection (Westerweel & Scarano 2005), 3x3, thr 2, eps 0.1 px ----
thr = 2; ep = 0.1; nb2 = 0;
for k = 1:nt
  for comp = 1:2
    if comp==1, F = dx(:,:,k); else, F = dy(:,:,k); end
    Fp = nan(ny+2,nx+2); Fp(2:end-1,2:end-1) = F;
    Nb = nan(ny,nx,8); cc=0;
    for a=-1:1, for b=-1:1, if a==0&&b==0, continue; end; cc=cc+1; Nb(:,:,cc)=Fp((2:end-1)+a,(2:end-1)+b); end, end
    Fm = median(Nb,3,'omitnan'); rm = median(abs(Nb-Fm),3,'omitnan');
    nval = sum(~isnan(Nb),3);
    r0 = abs(F-Fm)./(rm+ep); b0 = r0>thr & nval>=3;     % tested only with >= 3 valid neighbours
    if comp==1, B = b0; else, B = B | b0; end
  end
  B = B & ~isnan(dx(:,:,k));
  nb2 = nb2 + nnz(B);
  t1 = dx(:,:,k); t1(B)=NaN; dx(:,:,k)=t1; t2 = dy(:,:,k); t2(B)=NaN; dy(:,:,k)=t2;
end
dx(repmat(mask_cyl,1,1,nt)) = NaN; dy(repmat(mask_cyl,1,1,nt)) = NaN;
valid = ~isnan(dx);
fprintf('Vectors: %d total, NaN from processing %.1f%%, removed by |disp|>8px %.3f%%, by UOD %.2f%%, final valid %.1f%%\n', ...
   numel(dx), 100*mean(nan0(:)), 100*nb1/numel(dx), 100*nb2/numel(dx), 100*mean(valid(:)));
% ---- velocities ----
u = dx*mag/dt; v = dy*mag/dt;       % m/s
vf = mean(valid,3);                  % valid fraction per point
stat_ok = vf >= 0.5 & ~mask_cyl;     % enough samples for statistics
% sign check: upstream of cylinder, above centre -> v>0
V0 = mean(v,3,'omitnan'); up = X>-1.2 & X<-0.7;
fprintf('Mean v upstream above/below centre: %.4f / %.4f m/s\n', mean(V0(up & Y>0.3 & Y<0.8),'omitnan'), mean(V0(up & Y<-0.3 & Y>-0.8),'omitnan'));
% ---- statistics ----
U = mean(u,3,'omitnan'); V = mean(v,3,'omitnan');
up_ = u-U; vp_ = v-V;
uu = mean(up_.^2,3,'omitnan'); vv = mean(vp_.^2,3,'omitnan'); uv = mean(up_.*vp_,3,'omitnan');
clear up_ vp_
U(~stat_ok)=NaN; V(~stat_ok)=NaN; uu(~stat_ok)=NaN; vv(~stat_ok)=NaN; uv(~stat_ok)=NaN;
% local velocities beside the cylinder, used by A2/A4/A5 (Utop). Uinf and this ReD are NOT the
% report's reference values: the report uses u_b and Re_D = u_b D/nu from A2.
% free stream: upstream column band, outside |y|>1 (FOV left part above cylinder)
fs = X>-1 & X<-0.6 & abs(Y)>1.0 & stat_ok;
Uinf = mean(U(fs),'omitnan');
fsTop = X>1 & Y>1.3 & stat_ok; Utop = mean(U(fsTop),'omitnan');
ReD = Uinf*D/nu;
fprintf('local U beside the cylinder (upstream, |y|>D) = %.4f m/s, U top region = %.4f m/s (not the report reference; see A2)\n', Uinf, Utop);
% grid spacing (uniform)
hx = abs(X(1,2)-X(1,1))*D; hy = abs(Y(2,1)-Y(1,1))*D; sy = sign(Y(2,1)-Y(1,1));
[dUdx,~] = gradient(U,hx,hy*sy); [~,dUdy] = gradient(U,hx,hy*sy);
[dVdx,~] = gradient(V,hx,hy*sy); [~,dVdy] = gradient(V,hx,hy*sy);
Wz = dVdx - dUdy;                                  % 1/s
k2 = 0.5*(uu+vv);                                  % TKE, measured in-plane part (w' is not measured)
save([res 'B_stats.mat'],'X','Y','U','V','uu','vv','uv','Wz','k2','vf','stat_ok','mask_cyl', ...
     'Uinf','Utop','ReD','D','mag','dt','nu','rho','hx','hy','sy','nb1','nb2','nan0','-v7.3');
save([res 'B_velocity.mat'],'X','Y','u','v','D','mag','dt','Uinf','-v7.3');
fprintf('B1 saved. nt=%d grid=%dx%d hx=%.2f mm\n', nt, ny, nx, hx*1e3);
