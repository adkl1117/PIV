% A3  Dissipation rate, Kolmogorov scales and particle Stokes number
%     Member A, report chapter 2 (table "Particles") and chapter 5 (errors).
%   The worksheet prescribes eps = u_b^3/D. It is reported next to estimates from the data:
%   1. 2/3 law on the stochastic part and 0.5 u''^3/L11 (from s9 part 5)
%   2. structure functions, direct gradient estimate, spatial spectra, local eps map
%      (from the review scripts r2_kolmo.m and r3_figs.m) -> figure R01
%   3. particle table: tau_p, settling velocity, eta, tau_eta, Stokes number for every eps
% Reads   B/B_stats.mat, B/B_velocity.mat, C/C_pod.mat (phase averages), A/A_inflow.mat (U0, u_b),
%         Data/PIV_Data_Bulk.mat
% Writes  A/A_kolmogorov.mat, A/A_particles.mat, A/R01_kolmogorov_spectra.png
clear; close all;
addpath(fullfile(fileparts(mfilename('fullpath')),'..','common'));
c = piv_cfg(); out = c.A; root = c.data;
S = load([c.B 'B_stats.mat']); load([c.B 'B_velocity.mat'],'u','v');
I = load([c.A 'A_inflow.mat'],'U0','ub'); U0 = I.U0; ub = I.ub;
A = load([c.C 'C_pod.mat'],'Uph','Vph','phi','use','nbin','modes','a','lam50'); A.U0 = U0;
D = S.D; nu = S.nu; nt = size(u,3);
bin = discretize(A.phi, linspace(-pi,pi,A.nbin+1));

%% 1. 2/3 law on the stochastic part, and the integral scale (s9 part 5)
xvf = S.X(1,:); yvf = flipud(S.Y(:,1)); hx = mean(diff(xvf))*D;
uf = flipud(u); Uphf = flipud(A.Uph);
sel_y = find(yvf>-0.55 & yvf<0.75); sel_x = find(xvf>1.0 & xvf<2.6);
rr = 1:6; DLL = zeros(size(rr)); nn = DLL; Ruu = zeros(1,30); nR = Ruu;
for k = 1:nt
  if ~A.use(k), continue; end
  f_ = uf(sel_y,sel_x,k) - Uphf(sel_y,sel_x,bin(k));
  for j = rr
    d = f_(:,1+j:end) - f_(:,1:end-j); g_ = ~isnan(d); DLL(j) = DLL(j) + sum(d(g_).^2); nn(j) = nn(j) + nnz(g_);
  end
  f0 = f_ - mean(f_(:),'omitnan');
  for j = 0:29
    p_ = f0(:,1:end-j).*f0(:,1+j:end); g_ = ~isnan(p_); Ruu(j+1) = Ruu(j+1) + sum(p_(g_)); nR(j+1) = nR(j+1) + nnz(g_);
  end
end
clear uf Uphf
DLL = DLL./nn; Ruu = Ruu./nR; rho_ = Ruu/Ruu(1); z = find(rho_<=0,1); if isempty(z), z = numel(rho_); end
L11_s9 = trapz((0:z-1)*hx, rho_(1:z)); urms_s9 = sqrt(Ruu(1));
eps23 = (DLL/2.0).^1.5./(rr*hx); eps_L11 = 0.5*urms_s9^3/L11_s9;
fprintf('u''''_rms = %.4f m/s (%.2f U0), L11 = %.1f mm (%.2f D)\n', urms_s9, urms_s9/U0, L11_s9*1e3, L11_s9/D);
fprintf('eps from 2/3 law at r = 1..6 h: %s m^2/s^3\n', mat2str(eps23,2));
fprintf('eps = 0.5 u^3/L11 = %.2e; eps = u^3/L11 = %.2e; worksheet u_b^3/D = %.2e\n', eps_L11, urms_s9^3/L11_s9, ub^3/D);
for e = [2e-4 9e-4 ub^3/D], fprintf('  eps %.1e: eta = %.0f um, tau = %.1f ms\n', e, (nu^3/e)^0.25*1e6, sqrt(nu/e)*1e3); end

%% 2. structure functions, spectra, Kolmogorov scales (review script r2_kolmo)
X=S.X; Y=S.Y; h=S.hx; mag=S.mag; dt=S.dt;
xv=X(1,:); yv=Y(:,1); [ny,nx,nt]=size(u);
fprintf('U0=%.4f m/s, h=%.3f mm, nu=%.3g\n',U0,h*1e3,nu);
ut = single(u - S.U); vt = single(v - S.V);          % total (coherent + random)
ur = nan(size(u),'single'); vr = ur;
for k=1:nt
  if A.use(k), ur(:,:,k) = u(:,:,k)-A.Uph(:,:,bin(k)); vr(:,:,k) = v(:,:,k)-A.Vph(:,:,bin(k)); end
end
clear u v
rowsW = find(yv>=-0.55 & yv<=0.75); colsW = find(xv>=1.0 & xv<=2.58);
rowsY = find(yv>=-1.0 & yv<=1.3);   colsY = find(xv>=1.8 & xv<=2.58);
maxLx = numel(colsW)-1; maxLy = numel(rowsY)-1;
W.rx = (1:maxLx)*h; W.ry = (1:maxLy)*h;
[W.Dux,W.Cux,W.S3ux,W.Fux,W.var_ux] = sfx(ur,rowsW,colsW,maxLx);   % longitudinal (u along x)
[W.Dvx,W.Cvx,~,W.Fvx,W.var_vx]   = sfx(vr,rowsW,colsW,maxLx);     % transverse
[W.Dvy,W.Cvy,W.S3vy,W.Fvy,W.var_vy] = sfy(vr,rowsY,colsY,maxLy);  % longitudinal (v along y)
[W.Duy,W.Cuy,~,~,W.var_uy]       = sfy(ur,rowsY,colsY,maxLy);     % transverse
[T.Dux,T.Cux,~,~,T.var_ux] = sfx(ut,rowsW,colsW,maxLx);
[T.Dvx,T.Cvx,~,~,T.var_vx] = sfx(vt,rowsW,colsW,maxLx);
[T.Dvy,T.Cvy,~,~,T.var_vy] = sfy(vt,rowsY,colsY,maxLy);
% ---------- empty flume ----------
B = load([root 'Data/PIV_Data_Bulk.mat']); B=B.pivdata;
ubk = B.dispX*mag/dt; vbk = B.dispY*mag/dt; bad = hypot(B.dispX,B.dispY)>8;
md = median(ubk,3,'omitnan'); s_ = 1.4826*median(abs(ubk-md),3,'omitnan'); bad = bad | abs(ubk-md)>6*s_;
ubk(bad)=NaN; vbk(bad)=NaN; ubk = single(ubk - mean(ubk,3,'omitnan')); vbk = single(vbk - mean(vbk,3,'omitnan'));
rowsB = find(yv>=-1.1 & yv<=1.45); colsB = 2:85; maxLb = numel(colsB)-1; Bk.rx=(1:maxLb)*h;
[Bk.Dux,Bk.Cux,Bk.S3ux,Bk.Fux,Bk.var_ux] = sfx(ubk,rowsB,colsB,maxLb);
[Bk.Dvx,Bk.Cvx,~,~,Bk.var_vx] = sfx(vbk,rowsB,colsB,maxLb);
fm = squeeze(mean(mean(ubk(rowsB,colsB,:),1,'omitnan'),2,'omitnan'));
fprintf('Bulk: urms=%.2f mm/s, vrms=%.2f mm/s, rms of FOV-mean u per frame=%.2f mm/s, Cux(r=40h)=%.2f\n', 1e3*sqrt(Bk.var_ux),1e3*sqrt(Bk.var_vx),1e3*std(fm),Bk.Cux(40));
% ---------- noise estimate: intercept of D(r) vs r^(2/3) using r=h,2h ----------
nz = @(Dr,r) max(0, (Dr(1)*r(2)^(2/3)-Dr(2)*r(1)^(2/3))/(r(2)^(2/3)-r(1)^(2/3))/2);
fprintf('Noise (intercept) estimate sigma_n: bulk u %.2f, bulk v %.2f, wake-random u %.2f mm/s (1 px = %.1f mm/s)\n', ...
  1e3*sqrt(nz(Bk.Dux,Bk.rx)),1e3*sqrt(nz(Bk.Dvx,Bk.rx)),1e3*sqrt(nz(W.Dux,W.rx)), 1e3*mag/dt);
% ---------- epsilon estimates (wake random part) ----------
C2 = 2.0;
eps2L = (W.Dux/C2).^1.5./W.rx;
eps2T = (W.Dvx/(4/3*C2)).^1.5./W.rx;
eps3  = -1.25*W.S3ux.*W.Dux.^1.5./W.rx;
eps2Ly = (W.Dvy/C2).^1.5./W.ry; eps3y = -1.25*W.S3vy.*W.Dvy.^1.5./W.ry;
[epsD, grads] = epsdirect(ur,vr,rowsW,colsW,h,S.sy,nu);
iz = find(W.Cux<0,1); if isempty(iz), iz = numel(W.Cux)+1; end
L11 = h*trapz([1 W.Cux(1:iz-1)]);
urms = sqrt(W.var_ux); vrms=sqrt(W.var_vx);
epsL = 0.5*urms^3/L11;
fprintf('\nWAKE random part: urms=%.2f vrms=%.2f mm/s (%.3f, %.3f U0), L11=%.1f mm (%.2f D)\n',1e3*urms,1e3*vrms,urms/U0,vrms/U0,L11*1e3,L11/D);
fprintf('WAKE total fluct: urms=%.2f vrms=%.2f mm/s\n',1e3*sqrt(T.var_ux),1e3*sqrt(T.var_vx));
fprintf('Cux random r=1..10: %s\n', mat2str(round(W.Cux(1:10),3)));
fprintf('r/h  :'); fprintf('%8d',1:8); fprintf('\n');
fprintf('eps2L:'); fprintf('%10.2e',eps2L(1:8)); fprintf('\n');
fprintf('eps2T:'); fprintf('%10.2e',eps2T(1:8)); fprintf('\n');
fprintf('eps3 :'); fprintf('%10.2e',eps3(1:8)); fprintf('\n');
fprintf('eps2Ly:'); fprintf('%10.2e',eps2Ly(1:8)); fprintf('\n');
fprintf('eps3y:'); fprintf('%10.2e',eps3y(1:8)); fprintf('\n');
fprintf('S3 long (x):'); fprintf('%7.3f',W.S3ux(1:10)); fprintf('\n');
fprintf('S3 long (y):'); fprintf('%7.3f',W.S3vy(1:10)); fprintf('\n');
fprintf('Flatness du (x) r=1,2,4,8,16,32 h: %s\n', mat2str(round(W.Fux([1 2 4 8 16 min(32,end)]),2)));
fprintf('D_NN/D_LL along x r=1..10: %s\n', mat2str(round(W.Dvx(1:10)./W.Dux(1:10),2)));
fprintf('eps_direct=%.2e  eps_large=%.2e  worksheet u_b^3/D=%.2e  U0^3/D=%.2e\n', epsD, epsL, ub^3/D, U0^3/D);
fprintf('gradient isotropy: <(du/dy)^2>/<(du/dx)^2>=%.2f (iso 2), <(dv/dx)^2>/<(du/dx)^2>=%.2f (iso 2), <(dv/dy)^2>/<(du/dx)^2>=%.2f (iso 1)\n', grads(2)/grads(1), grads(3)/grads(1), grads(4)/grads(1));
epsSF = median([eps2L(3:6) eps3(3:6)]);
for e = [epsSF epsD ub^3/D]
  eta = (nu^3/e)^0.25; lam = sqrt(15*nu*urms^2/e); Rel = urms*lam/nu;
  fprintf('eps=%.2e -> eta=%.0f um, tau_eta=%.1f ms, v_K=%.1f mm/s, lambda=%.2f mm, Re_lambda=%.0f, h/eta=%.1f, W/eta=%.1f, L11/eta=%.0f\n', ...
     e, eta*1e6, 1e3*sqrt(nu/e), 1e3*(nu*e)^0.25, lam*1e3, Rel, h/eta, 2*h/eta, L11/eta);
end
% ---------- spectra from correlation (Wiener-Khinchin, Hann lag window) ----------
kx = linspace(0,pi/h,200)';
W.E11 = specC(W.var_ux,W.Cux,kx,h); W.E22 = specC(W.var_vx,W.Cvx,kx,h);
T.E11 = specC(T.var_ux,T.Cux,kx,h); T.E22 = specC(T.var_vx,T.Cvx,kx,h);
Bk.E11 = specC(Bk.var_ux,Bk.Cux,kx,h); Bk.E22 = specC(Bk.var_vx,Bk.Cvx,kx,h);
[W.kf,W.E11f,W.nrow] = fftrows(ur,rowsW,colsW,h);
[Bk.kf,Bk.E11f,Bk.nrow] = fftrows(ubk,rowsB,colsB,h);
fprintf('gap-free rows used for FFT check: wake %d, bulk %d\n', W.nrow, Bk.nrow);
% ---------- local epsilon map (r = 2h) ----------
epsMap = nan(ny,nx); r2=2;
for i=3:ny-2, for j=3:nx-2
  if ~S.stat_ok(i,j) || ~S.stat_ok(i,j+r2) || ~S.stat_ok(i-r2,j), continue; end
  dux = ur(i,j+r2,:)-ur(i,j,:); dvy = vr(i-r2,j,:)-vr(i,j,:);
  d1 = mean(dux.^2,'omitnan'); d2 = mean(dvy.^2,'omitnan');
  epsMap(i,j) = 0.5*((d1/C2)^1.5 + (d2/C2)^1.5)/(r2*h);
end, end
eps2L_T = (T.Dux/C2).^1.5./W.rx;
fprintf('eps2L using TOTAL fluct r=3..6h: %s (random: %s)\n', mat2str(eps2L_T(3:6),3), mat2str(eps2L(3:6),3));
save([out 'A_kolmogorov.mat'],'W','T','Bk','kx','eps2L','eps2T','eps3','eps2Ly','eps3y','epsD','epsL','epsSF','L11','urms','vrms','epsMap','X','Y','h','nu','D','U0','grads','eps2L_T', ...
     'eps23','eps_L11','L11_s9','urms_s9');
clear ut vt ur vr ubk vbk

%% R01: Kolmogorov-scaled spectra, structure functions, local eps map (review script r3_figs)
R = load([out 'A_kolmogorov.mat']);
h = R.h; W = R.W; Bk = R.Bk; T = R.T;
Wwin = 32*h/16;                     % 32 px window = 2 vector spacings
urms2 = 0.5*(W.var_ux+W.var_vx);
kx = R.kx(2:end); E11m = W.E11(2:end); E22m = W.E22(2:end);
fitband = kx*Wwin/2 < 1.2 & kx > 2*pi/(30*h);
cost = @(le) model_cost(10^le, nu, urms2, kx, E11m, Wwin, fitband);
le = fminbnd(cost, -5, -2); epsF = 10^le;
[E11mod, E22mod, Rel] = pope_1d(epsF, nu, urms2, kx);
eta = (nu^3/epsF)^0.25; vK = (nu*epsF)^0.25; Ek = (epsF*nu^5)^0.25;
fprintf('Spectral fit: eps = %.2e m^2/s^3, Re_lambda = %.0f, eta = %.0f um, tau_eta = %.0f ms, h/eta = %.1f\n', epsF, Rel, eta*1e6, 1e3*sqrt(nu/epsF), h/eta);
Hf = (sin(kx*Wwin/2)./(kx*Wwin/2)).^2;      % 1-D top-hat transfer function
pxv = mag/dt; nfl = @(s) (s*pxv)^2*h/pi;    % noise floor for sigma_n = 0.05 / 0.1 px
epsR = ub^3/D; etaR = (nu^3/epsR)^0.25;     % worksheet value for comparison
f = figure('Color','w','Position',[50 50 1500 1000],'Visible','off');
tiledlayout(2,3,'TileSpacing','compact','Padding','compact');
nexttile; hold on; box on; grid on
loglog(kx*eta, E11m/Ek, 'b-', 'LineWidth',2); loglog(kx*eta, E22m/Ek, 'r-', 'LineWidth',2);
loglog(kx*eta, T.E11(2:end)/Ek, 'b:', 'LineWidth',1.2); loglog(kx*eta, T.E22(2:end)/Ek, 'r:', 'LineWidth',1.2);
loglog(Bk.kf(2:end)*eta, Bk.E11f(2:end)/Ek, '-', 'Color',[0.4 0.4 0.4], 'LineWidth',1.5);
loglog(kx*eta, E11mod/Ek, 'k--'); loglog(kx*eta, E11mod.*Hf/Ek, 'k-', 'LineWidth',1);
loglog(kx*eta, E22mod.*Hf/Ek, 'k-.', 'LineWidth',1);
kk = logspace(-2.2,-0.6,10); loglog(kk, 0.49*kk.^(-5/3), 'g-', 'LineWidth',2);
yline(nfl(0.1)/Ek,'m--'); yline(nfl(0.05)/Ek,'m:');
xline(pi*eta/h,'k:'); xline(2*pi*eta/Wwin,'k:');
set(gca,'XScale','log','YScale','log'); xlim([3e-3 1]); ylim([1e-1 1e5]);
xlabel('k_1 \eta'); ylabel('E(k_1) / (\epsilon\nu^5)^{1/4}');
title(sprintf('(a) Kolmogorov-scaled spatial spectra, \\epsilon = %.1e, Re_\\lambda \\approx %.0f', epsF, Rel));
legend({'E_{11} wake, stochastic','E_{22} wake, stochastic','E_{11} wake, total','E_{22} wake, total','E_{11} empty flume (FFT)', ...
  'Pope model E_{11}','model E_{11} \times window','model E_{22} \times window','0.49 (k\eta)^{-5/3}','noise 0.1 px','noise 0.05 px'},'Location','southwest','FontSize',7);
text(pi*eta/h,2e4,' Nyquist','FontSize',8); text(2*pi*eta/Wwin,6e3,' 2\pi/W','FontSize',8);
nexttile; hold on; box on; grid on
semilogx(kx*eta, (kx*eta).^(5/3).*E11m/Ek, 'b-','LineWidth',2);
semilogx(kx*eta, (kx*eta).^(5/3).*E22m/Ek, 'r-','LineWidth',2);
semilogx(kx*eta, (kx*eta).^(5/3).*E11mod.*Hf/Ek, 'k-'); semilogx(kx*eta, (kx*eta).^(5/3).*E22mod.*Hf/Ek, 'k-.');
semilogx(kx*eta, (kx*eta).^(5/3).*E11mod/Ek, 'k--');
yline(0.49,'g-','C_1 = 0.49','LineWidth',1.5); yline(0.65,'g--','4/3 C_1 = 0.65');
set(gca,'XScale','log'); xlim([3e-3 1]); ylim([0 1.2]);
xlabel('k_1 \eta'); ylabel('(k_1\eta)^{5/3} E / (\epsilon\nu^5)^{1/4}');
title('(b) Compensated spectra: no plateau = no inertial range');
legend({'E_{11} stoch.','E_{22} stoch.','model E_{11}\timesH','model E_{22}\timesH','model E_{11}'},'Location','northeast','FontSize',8);
nexttile; hold on; box on; grid on
ls = gradient(log(E11m), log(kx)); ls22 = gradient(log(E22m), log(kx));
lsm = gradient(log(E11mod), log(kx)); lsmH = gradient(log(E11mod.*Hf), log(kx));
semilogx(kx*eta, ls, 'b-','LineWidth',2); semilogx(kx*eta, ls22, 'r-','LineWidth',2);
semilogx(kx*eta, lsm, 'k--'); semilogx(kx*eta, lsmH, 'k-');
yline(-5/3,'g-','-5/3','LineWidth',1.5); set(gca,'XScale','log'); xlim([3e-3 1]); ylim([-6 1]);
xlabel('k_1 \eta'); ylabel('d ln E / d ln k_1'); title('(c) Local spectral slope');
legend({'E_{11} stoch.','E_{22} stoch.','model','model \times window'},'Location','southwest','FontSize',8);
nexttile; hold on; box on; grid on
r = W.rx; ry = W.ry;
semilogx(r/eta, W.Dux./(epsF*r).^(2/3), 'b-o','LineWidth',1.5,'MarkerSize',3);
semilogx(r/eta, W.Dvx./(epsF*r).^(2/3), 'r-o','LineWidth',1.5,'MarkerSize',3);
semilogx(ry/eta, W.Dvy./(epsF*ry).^(2/3), 'b--','LineWidth',1.2);
semilogx(ry/eta, W.Duy./(epsF*ry).^(2/3), 'r--','LineWidth',1.2);
yline(2.0,'g-','C_2 = 2.0'); yline(8/3,'g--','4/3 C_2');
set(gca,'XScale','log'); xlabel('r / \eta'); ylabel('D(r) / (\epsilon r)^{2/3}');
title('(d) Compensated 2nd-order structure functions');
legend({'D_{LL}, r along x','D_{NN}, r along x','D_{LL}, r along y','D_{NN}, r along y'},'Location','southeast','FontSize',8);
nexttile; hold on; box on; grid on
yyaxis left
semilogx(r/eta, W.Dvx./W.Dux, 'k-o','MarkerSize',3,'LineWidth',1.5); yline(4/3,'k--','4/3 (isotropic)');
ylabel('D_{NN}/D_{LL}'); ylim([0.8 2]);
yyaxis right
semilogx(r/eta, -W.S3ux, 'b-','LineWidth',1.5); semilogx(ry/eta, -W.S3vy, 'b--','LineWidth',1.5);
semilogx(r/eta, W.Fux/10, 'm-','LineWidth',1.5); yline(0.4,'b:','-S_3 \approx 0.4');
ylabel('-S_3 (blue),  F/10 (magenta)'); ylim([-0.1 1]); set(gca,'XScale','log');
xlabel('r / \eta'); title('(e) Isotropy ratio, -skewness and flatness of \deltau_L');
nexttile; Xm = R.X; Ym = R.Y; em = R.epsMap*D/ub^3;
pcolor(Xm,Ym,em); shading flat; axis equal tight; colormap(gca, parula); cb = colorbar; cb.Label.String = '\epsilon D / u_b^3  (from D_{LL}(2h), stochastic part)';
caxis([0 0.13]); hold on; th = linspace(0,2*pi,200); fill(0.5*cos(th),0.5*sin(th),[0.25 0.25 0.25]);
xlabel('x/D'); ylabel('y/D'); title(sprintf('(f) Local dissipation; the worksheet value u_b^3/D is \\epsilon D/u_b^3 = %.0f', epsR*D/ub^3));
exportgraphics(f,[out 'R01_kolmogorov_spectra.png'],'Resolution',140); close(f);
band = kx*eta > 0.01 & kx*eta < 0.1;
fprintf('local slope E11 in k*eta 0.01-0.1: min %.2f max %.2f mean %.2f; E22: mean %.2f\n', min(ls(band)), max(ls(band)), mean(ls(band)), mean(ls22(band)));
cmp = (kx*eta).^(5/3).*E11m/Ek; fprintf('max compensated E11 = %.2f at k*eta = %.3f\n', max(cmp), kx(find(cmp==max(cmp),1))*eta);
fprintf('bulk spectrum high-k floor: E11(kmax)=%.2e vs noise 0.1px %.2e, 0.05px %.2e\n', Bk.E11f(end), nfl(0.1), nfl(0.05));
fprintf('wake E11(kmax)=%.2e ; ratio wake/noise(0.1px) = %.1f\n', E11m(end), E11m(end)/nfl(0.1));
fprintf('worksheet eps -> eta=%.0f um; with fitted eps eta=%.0f um; v_K=%.1f mm/s vs noise 0.1px=%.1f mm/s\n', etaR*1e6, eta*1e6, vK*1e3, 0.1*pxv*1e3);
em2 = R.epsMap; fprintf('local eps map: median %.2e, 95th pct %.2e, max %.2e m^2/s^3 (eps D/u_b^3 median %.3f, max %.3f)\n', median(em2(:),'omitnan'), prctile(em2(:),95), max(em2(:)), median(em(:),'omitnan'), max(em(:)));

%% 3. particle table (worksheet "Particles"): Stokes number for the worksheet and the data-based eps
mu = c.rho*nu; tau_p = c.rho_p*c.dp^2/(18*mu); ws = (c.rho_p-c.rho)*c.g*c.dp^2/(18*mu);
eps_data = [eps_L11 epsL epsSF epsD epsF];
eps_names = {'0.5u^3/L11 (stoch.)','0.5u^3/L11 (r2)','structure functions','direct gradients','spectral fit'};
cases = {'worksheet u_b^3/D', ub^3/D; 'data, lowest', min(eps_data); 'data, highest', max(eps_data)};
fprintf('\nparticles: d_p = %.0f um, rho_p = %.0f kg/m^3, tau_p = %.3f ms, settling w_s = %.4f mm/s (%.1e u_b)\n', ...
  c.dp*1e6, c.rho_p, tau_p*1e3, ws*1e3, ws/ub);
for k = 1:numel(eps_data), fprintf('  data eps, %-22s %.2e m^2/s^3\n', eps_names{k}, eps_data(k)); end
fprintf('%-20s %12s %10s %12s %10s %10s\n','case','eps [m2/s3]','eta [um]','tau_eta [ms]','v_K[mm/s]','Stokes');
ptab = zeros(size(cases,1),5);
for k = 1:size(cases,1)
  e = cases{k,2}; eta_ = (nu^3/e)^0.25; te = sqrt(nu/e); vk_ = (nu*e)^0.25;
  ptab(k,:) = [e eta_ te vk_ tau_p/te];
  fprintf('%-20s %12.2e %10.0f %12.1f %10.2f %10.4f\n', cases{k,1}, e, eta_*1e6, te*1e3, vk_*1e3, tau_p/te);
end
save([out 'A_particles.mat'],'tau_p','ws','eps_data','eps_names','cases','ptab');
disp('A3 done');

% ======================= functions =======================
function [Dr,Cr,S3,Fl,var0] = sfx(F,rows,cols,maxL)
  G = double(F(rows,cols,:)); var0 = mean(G(:).^2,'omitnan');
  Dr=zeros(1,maxL); Cr=Dr; S3=Dr; Fl=Dr;
  for r=1:maxL
    a = G(:,1:end-r,:); b = G(:,1+r:end,:); d = b-a;
    m2 = mean(d(:).^2,'omitnan'); Dr(r)=m2; S3(r)=mean(d(:).^3,'omitnan')/m2^1.5; Fl(r)=mean(d(:).^4,'omitnan')/m2^2;
    p = a.*b; Cr(r) = mean(p(:),'omitnan')/var0;
  end
end
function [Dr,Cr,S3,Fl,var0] = sfy(F,rows,cols,maxL)
  G = double(F(rows(end:-1:1),cols,:)); G = permute(G,[2 1 3]);
  [Dr,Cr,S3,Fl,var0] = sfx(G,1:size(G,1),1:size(G,2),maxL);
end
function E = specC(var0,C,kx,h)
  N = numel(C); r = 1:N; w = cos(pi*r/(2*(N+1))).^2;
  E = (h/pi)*( var0 + 2*sum( (C.*var0.*w).*cos(kx*r*h), 2) );
end
function [e,g] = epsdirect(ur,vr,rows,cols,h,sy,nu)
  U = double(ur(rows,cols,:)); V = double(vr(rows,cols,:));
  dudx = (U(2:end-1,3:end,:)-U(2:end-1,1:end-2,:))/(2*h); dvdx = (V(2:end-1,3:end,:)-V(2:end-1,1:end-2,:))/(2*h);
  dudy = sy*(U(3:end,2:end-1,:)-U(1:end-2,2:end-1,:))/(2*h); dvdy = sy*(V(3:end,2:end-1,:)-V(1:end-2,2:end-1,:))/(2*h);
  m = @(q) mean(q(:),'omitnan');
  g = [m(dudx.^2) m(dudy.^2) m(dvdx.^2) m(dvdy.^2)];
  e = 3*nu*( g(1)+g(4)+g(2)+g(3) + 2*m(dudy.*dvdx) + (2/3)*m(dudx.*dvdy) );
end
function [k,E,nrow] = fftrows(F,rows,cols,h)
  G = double(F(rows,cols,:)); N = numel(cols); w = 0.5-0.5*cos(2*pi*(0:N-1)/(N-1));
  E = zeros(1,floor(N/2)+1); nrow=0;
  for i=1:size(G,1), for t=1:size(G,3)
    s = squeeze(G(i,:,t)); if any(isnan(s)), continue; end
    s = s-mean(s); f = fft(s.*w); E = E+abs(f(1:floor(N/2)+1)).^2; nrow=nrow+1;
  end, end
  E = E/max(nrow,1) * 2*h/(2*pi*sum(w.^2)/N*N); k = (0:floor(N/2))*2*pi/(N*h);
end
function c = model_cost(eps_, nu, urms2, kx, E11m, Wwin, band)
  E = pope_1d(eps_, nu, urms2, kx); Hf = (sin(kx*Wwin/2)./(kx*Wwin/2)).^2;
  c = sum((log(E(band).*Hf(band)) - log(E11m(band))).^2);
end
function [E11, E22, Rel] = pope_1d(eps_, nu, urms2, k1)
  % Pope (2000) model spectrum, constants solved for given eps and u'^2
  kt = 1.5*urms2; L = kt^1.5/eps_; eta = (nu^3/eps_)^0.25;
  Rel = urms2*sqrt(15/(nu*eps_));
  C = 1.5; p0 = 2; beta = 5.2;
  kap = logspace(log10(1e-3/L), log10(5/eta), 3000)';
  Ef = @(cL,ce) C*eps_^(2/3)*kap.^(-5/3).*((kap*L)./sqrt((kap*L).^2+cL)).^(5/3+p0).*exp(-beta*(((kap*eta).^4+ce^4).^0.25-ce));
  res = @(p) [trapz(kap,Ef(exp(p(1)),exp(p(2))))/kt-1; 2*nu*trapz(kap,kap.^2.*Ef(exp(p(1)),exp(p(2))))/eps_-1];
  p = fminsearch(@(p) sum(res(p).^2), [log(6.78) log(0.4)], optimset('TolX',1e-8,'TolFun',1e-12,'MaxFunEvals',4000));
  E = Ef(exp(p(1)),exp(p(2)));
  E11 = zeros(size(k1)); E22 = E11;
  for i=1:numel(k1)
    m = kap>=k1(i); kk = kap(m); EE = E(m);
    E11(i) = trapz(kk, EE./kk.*(1-k1(i)^2./kk.^2));
    E22(i) = 0.5*trapz(kk, EE./kk.*(1+k1(i)^2./kk.^2));
  end
end
