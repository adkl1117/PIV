% B2  Derived quantities of the time-averaged field
%     Member B, report chapter 4 (mean field).
%   Centreline velocity and rms, recirculation length L_r, wake deficit and half-width at six
%   stations, upper-side reversal of the tangential velocity (separation estimate),
%   running mean / rms and PDFs at two points (convergence, peak locking).
% Reads   B/B_stats.mat, B/B_velocity.mat, A/A_inflow.mat (U0)
% Writes  B/B_mean.mat
clear; close all;
addpath(fullfile(fileparts(mfilename('fullpath')),'..','common'));
c = piv_cfg(); res = c.B;
S = load([res 'B_stats.mat']); load([res 'B_velocity.mat'],'u','v');
I = load([c.A 'A_inflow.mat'],'U0'); U0 = I.U0;
X = S.X; Y = S.Y; D = S.D;

%% centreline, recirculation length, wake stations
yv = Y(:,1); xv = X(1,:);
Ucl = interp1(yv, S.U, 0); Vcl = interp1(yv,S.V,0);
urmscl = interp1(yv,sqrt(S.uu),0); vrmscl = interp1(yv,sqrt(S.vv),0);
dn = xv>0.5 & ~isnan(Ucl); xs = xv(dn); us = Ucl(dn);
iz = find(us(1:end-1)<0 & us(2:end)>=0, 1, 'last');
if ~isempty(iz), Lr = xs(iz) - us(iz)*(xs(iz+1)-xs(iz))/(us(iz+1)-us(iz)); else, Lr = NaN; end
[Umin, im] = min(us);
fprintf('Recirculation: Lr (from centre) = %.3f D, from rear surface = %.3f D; min Ucl = %.3f U0 at x/D=%.2f\n', Lr, Lr-0.5, Umin/U0, xs(im));
vr = vrmscl(dn); [vmax, iv] = max(vr); fprintf('vrms max on centreline %.3f U0 at x/D=%.2f\n', vmax/U0, xs(iv));
stations = [0.75 1 1.25 1.5 2 2.5];
wake = zeros(numel(stations),4);
for q = 1:numel(stations)
  [~,ix] = min(abs(xv-stations(q))); p = S.U(:,ix); g_ = ~isnan(p);
  Ue = max(p(yv>0 & g_)); ud = Ue - min(p(abs(yv)<0.6 & g_)); half = Ue - ud/2;
  yy = yv(g_ & yv>0); pp = p(g_ & yv>0); [yy,o]=sort(yy); pp=pp(o);
  j = find(pp(1:end-1)<half & pp(2:end)>=half,1,'first');
  if isempty(j), bw=NaN; else, bw = yy(j)+(half-pp(j))*(yy(j+1)-yy(j))/(pp(j+1)-pp(j)); end
  wake(q,:) = [xv(ix) Ue/U0 ud/U0 bw];
  fprintf('x/D=%.2f: Ue=%.3f U0, deficit=%.3f U0, upper half-width y_1/2=%.3f D\n', wake(q,:));
end

%% separation estimate: reversal of tangential velocity on ring r = 0.66 D, upper side
th = linspace(0,pi,181); rr = 0.66; xr = -rr*cos(th); yr = rr*sin(th);
Ut = interp2(X(end:-1:1,:),Y(end:-1:1,:),S.U(end:-1:1,:),xr,yr).*sin(th) + interp2(X(end:-1:1,:),Y(end:-1:1,:),S.V(end:-1:1,:),xr,yr).*cos(th);
js = find(Ut(1:end-1)>0 & Ut(2:end)<=0,1,'first');
if ~isempty(js), sep = th(js)*180/pi; else, sep = NaN; end
fprintf('Upper-side reversal of tangential velocity at r=%.2fD: theta = %.1f deg from front stagnation\n', rr, sep);

%% convergence and PDFs (shear layer and centreline)
[~,ix] = min(abs(xv-1.5)); [~,iy] = min(abs(yv-0.45)); s_ = squeeze(u(iy,ix,:)); g_ = ~isnan(s_); s0 = s_; s0(~g_)=0;
cs = cumsum(s0)./cumsum(g_); cr = sqrt(max(cumsum(s0.^2)./cumsum(g_) - cs.^2,0));
conv.mean = cs; conv.rms = cr; conv.pt = [xv(ix) yv(iy)];
s2 = squeeze(v(iy,ix,:)); conv.pdf_u = s_(g_); conv.pdf_v = s2(~isnan(s2));
[~,ix2] = min(abs(xv-1.5)); [~,iy2] = min(abs(yv-0));
conv.pdf_v_cl = squeeze(v(iy2,ix2,:)); conv.pdf_u_cl = squeeze(u(iy2,ix2,:)); conv.pt_cl = [xv(ix2) yv(iy2)];

save([res 'B_mean.mat'],'Lr','Ucl','Vcl','urmscl','vrmscl','stations','wake','sep','Ut','th','rr','conv');
fprintf('B2 saved. L_r = %.3f D from the rear surface (%.3f D from the centre)\n', Lr-0.5, Lr);
