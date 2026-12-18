% B2  Derived quantities of the time-averaged field
%     Member B, report chapter 4 (mean field).
%   Centreline mean velocity and rms, recirculation length L_r (last change of sign of <u> from
%   negative to positive on y = 0, linear interpolation), running mean / rms and PDFs at two points
%   (convergence, peak locking). Velocities are quoted in units of u_b (A2).
% Reads   B/B_stats.mat, B/B_velocity.mat, A/A_inflow.mat (u_b)
% Writes  B/B_mean.mat
clear; close all;
addpath(fullfile(fileparts(mfilename('fullpath')),'..','common'));
c = piv_cfg(); res = c.B;
S = load([res 'B_stats.mat']); load([res 'B_velocity.mat'],'u','v');
I = load([c.A 'A_inflow.mat'],'ub'); ub = I.ub;
X = S.X; Y = S.Y;

%% centreline and recirculation length
yv = Y(:,1); xv = X(1,:);
Ucl = interp1(yv, S.U, 0); Vcl = interp1(yv,S.V,0);
urmscl = interp1(yv,sqrt(S.uu),0); vrmscl = interp1(yv,sqrt(S.vv),0);
dn = xv>0.5 & ~isnan(Ucl); xs = xv(dn); us = Ucl(dn);
Lr = zero_cross(xs, us, 'last');                     % from the cylinder centre [D]
[Umin, im] = min(us);
fprintf('Recirculation: Lr (from centre) = %.3f D, from rear surface = %.3f D; min Ucl = %.3f u_b at x/D=%.2f\n', Lr, Lr-0.5, Umin/ub, xs(im));
vr = vrmscl(dn); [vmax, iv] = max(vr); fprintf('vrms max on centreline %.3f u_b at x/D=%.2f\n', vmax/ub, xs(iv));

%% convergence and PDFs (shear layer and centreline)
[~,ix] = min(abs(xv-1.5)); [~,iy] = min(abs(yv-0.45)); s_ = squeeze(u(iy,ix,:)); g_ = ~isnan(s_); s0 = s_; s0(~g_)=0;
cs = cumsum(s0)./cumsum(g_); cr = sqrt(max(cumsum(s0.^2)./cumsum(g_) - cs.^2,0));
conv.mean = cs; conv.rms = cr; conv.pt = [xv(ix) yv(iy)];
s2 = squeeze(v(iy,ix,:)); conv.pdf_u = s_(g_); conv.pdf_v = s2(~isnan(s2));
[~,ix2] = min(abs(xv-1.5)); [~,iy2] = min(abs(yv-0));
conv.pdf_v_cl = squeeze(v(iy2,ix2,:)); conv.pdf_u_cl = squeeze(u(iy2,ix2,:)); conv.pt_cl = [xv(ix2) yv(iy2)];

save([res 'B_mean.mat'],'Lr','Ucl','Vcl','urmscl','vrmscl','conv');
fprintf('B2 saved. L_r = %.3f D from the rear surface (%.3f D from the centre)\n', Lr-0.5, Lr);
