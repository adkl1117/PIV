% A2  Boundary conditions: approach flow, discharge Q, bulk velocity u_b, Re, particle numbers
%     Member A, report chapter 2 "Experimental setup" (both parameter tables).
%   1. Empty-flume PIV: mean profile, U0 at cylinder height, inflow turbulence (from s4).
%   2. Non-dimensional numbers with U0 (from s4).
%   3. Discharge: integral of the measured profile + near-bed power law + top extrapolation +
%      side-wall factor, Monte Carlo over the unknowns, one-at-a-time sensitivity (from s6).
%   4. Numbers with u_b: Re, Fr, blockage, particle relaxation, settling, worksheet epsilon (from s6).
%   5. Checks: near-bed power law, Q with m down to 2, is the 10 % inflow turbulence real? (from s9)
% Reads   B/B_stats.mat (grid, magnification, dt), Data/PIV_Data_Bulk.mat
% Writes  A/A_inflow.mat  (U0, ub, Q, nd, nd2, bprof, ...)   <- hand-off to B and C
%         A/F15_bulk_flow.png, A/F17_discharge.png
clear; close all;
addpath(fullfile(fileparts(mfilename('fullpath')),'..','common'));
c = piv_cfg(); root = c.data; out = c.A;
st = piv_style(); C = st.C; ink2 = st.ink2; nodata = st.nodata; seq = st.seq; th = st.th;
S = load([c.B 'B_stats.mat'],'X','Y','U','D','mag','dt','nu','rho','Utop');
X = S.X; Y = S.Y; D = S.D; mag = S.mag; dt = S.dt; nu = S.nu; rho = S.rho;

%% 1. empty flume
Bk = load([root 'Data/PIV_Data_Bulk.mat']); Bk = Bk.pivdata;
ubk = Bk.dispX*mag/dt; vbk = Bk.dispY*mag/dt; bad = hypot(Bk.dispX,Bk.dispY)>8;
med = median(ubk,3,'omitnan'); s = 1.4826*median(abs(ubk-med),3,'omitnan'); bad = bad | abs(ubk-med)>6*s;
ubk(bad)=NaN; vbk(bad)=NaN; vfb = mean(~isnan(ubk),3);
Ub = mean(ubk,3,'omitnan'); Vb = mean(vbk,3,'omitnan'); urb = std(ubk,0,3,'omitnan'); vrb = std(vbk,0,3,'omitnan');
uvb = mean((ubk-Ub).*(vbk-Vb),3,'omitnan');
okb = vfb>0.5; Ub(~okb)=NaN; Vb(~okb)=NaN; urb(~okb)=NaN; vrb(~okb)=NaN; uvb(~okb)=NaN;
bprof.y = Y(:,1); bprof.U = mean(Ub,2,'omitnan'); bprof.V = mean(Vb,2,'omitnan');
bprof.urms = mean(urb,2,'omitnan'); bprof.vrms = mean(vrb,2,'omitnan'); bprof.uv = mean(uvb,2,'omitnan');
bprof.Ustd_x = std(Ub,0,2,'omitnan'); nb_t = size(ubk,3);
U0 = mean(bprof.U(abs(bprof.y)<=0.5));        % approach velocity at cylinder height
Ufov = mean(bprof.U,'omitnan');
fprintf('Bulk: U0(|y|<D/2)=%.4f, U_FOV=%.4f, Tu=%.2f%%, Tv=%.2f%%\n', U0, Ufov, ...
    100*mean(bprof.urms,'omitnan')/Ufov, 100*mean(bprof.vrms,'omitnan')/Ufov);
clear ubk vbk

%% 2. non-dimensional numbers with U0
mu = rho*nu; dp = c.dp; rp = c.rho_p; g = c.g;
tau_p = rp*dp^2/(18*mu); ws = (rp-rho)*g*dp^2/(18*mu);
eps_ = U0^3/D; tau_eta = sqrt(nu/eps_); eta_K = (nu^3/eps_)^0.25; v_K = (nu*eps_)^0.25;
St_k = tau_p/tau_eta; St_D = tau_p*U0/D; ReD = U0*D/nu; Rep = ws*dp/nu;
nd = struct('U0',U0,'Ufov',Ufov,'ReD',ReD,'ReD_Utop',S.Utop*D/nu,'mu',mu,'tau_p',tau_p,'ws',ws, ...
    'eps',eps_,'tau_eta',tau_eta,'eta_K',eta_K,'v_K',v_K,'St_k',St_k,'St_D',St_D,'Rep',Rep,'Utop',S.Utop);
disp(nd)

%% 3. discharge Q from the empty-flume profile
b = c.b; h = c.h;
% ---- measured part of the profile ----
y = bprof.y*D; u = bprof.U; g = ~isnan(u); y = y(g); u = u(g); [y,o] = sort(y); u = u(o);
ybot = min(y); ytop = max(y); Lfov = ytop - ybot;
Ucols = Ub(:,3:85); Ucols = Ucols(g,:); Ucols = Ucols(o,:); Ucols = fillmissing(Ucols,'linear',1,'EndValues','nearest'); Ucols = Ucols(:,all(~isnan(Ucols),1)); ncol = size(Ucols,2);
I_fov = trapz(y,u);                                     % m^2/s, measured part
u_bot = u(1); u_top = u(end);
pt = polyfit(y(end-5:end), u(end-5:end), 1); slope_top = pt(1);     % trend of the top 6 rows
fprintf('FOV covers %.1f mm of %.0f mm depth (%.0f %%), measured integral %.5f m^2/s, mean %.4f m/s\n', Lfov*1e3, h*1e3, 100*Lfov/h, I_fov, I_fov/Lfov);
% ---- Monte Carlo over the unknowns ----
rng(1); N = 2e5;
yb_lo_feas = ytop - h; yb_hi_feas = ybot;                % bed must lie below the FOV, surface above it
% (a) conservative: bed anywhere in the feasible range
% (b) given by the group: cylinder centre about 60 mm above the bed -> y_b = -60 mm, reading uncertainty +-3 mm
% (c) velocity maximum read as the velocity dip at z_max/h = 0.80-0.90
[~,im] = max(u); ymax = y(im);
yb_lo_dip = ymax - 0.90*h; yb_hi_dip = ymax - 0.80*h;
cases = {'conservative', yb_lo_feas, yb_hi_feas; 'best', -0.063, -0.057; 'dip', max(yb_lo_dip,yb_lo_feas), min(yb_hi_dip,yb_hi_feas)};
Q = struct();
for k = 1:3
  yb = cases{k,2} + (cases{k,3}-cases{k,2})*rand(N,1);
  gb = ybot - yb;  gt = h - Lfov - gb;                         % bottom / top gaps
  mb = 3 + 7*rand(N,1);                                       % near-bed power law 1/3 .. 1/10
  Ibot = u_bot*gb.*mb./(mb+1);
  wt = rand(N,1);                                             % top: between constant and linear trend
  Itop = u_top*gt + wt.*0.5*slope_top.*gt.^2;
  colpick = randi(ncol,N,1);                                  % statistical: one random column, its deviation scaled by 1/sqrt(ncol) (simplified, not a full bootstrap; columns are correlated by window overlap)
  Ifov_bs = arrayfun(@(kk) trapz(y,Ucols(:,kk)), 1:ncol)'; Ifov_bs = Ifov_bs - mean(Ifov_bs) + I_fov;
  Ifv = I_fov + (Ifov_bs(colpick)-I_fov)/sqrt(ncol);
  calib = 1 + 0.015*(2*rand(N,1)-1);                          % magnification +-1.5 %
  plock = 1 + 0.01*(2*rand(N,1)-1);                           % peak-locking bias of the mean +-1 %
  dl = min((0.5 + 0.5*rand(N,1))*h, b/2); mw = 5 + 4*rand(N,1);   % side-wall layers; in a 60 mm channel they meet at the centre plane
  kw = 1 - 2*dl./(b*(mw+1));
  ub_c = (Ibot + Ifv + Itop)/h .* calib .* plock;             % centre-plane depth-mean velocity
  Qc = b*h*ub_c.*kw;
  Q.(cases{k,1}) = struct('Q',Qc,'ub',Qc/(b*h),'ubc',ub_c,'kw',kw,'yb',yb);
  pr = prctile(Qc,[2.5 50 97.5])*1e3;
  fprintf('%-12s: y_b in [%.1f, %.1f] mm -> Q = %.2f l/s (95%%: %.2f .. %.2f), u_b = %.4f m/s, +-%.1f %%\n', cases{k,1}, cases{k,2}*1e3, cases{k,3}*1e3, ...
     mean(Qc)*1e3, pr(1), pr(3), mean(Qc)/(b*h), 100*(pr(3)-pr(1))/2/pr(2));
end
fprintf('naive Q = b*y0*mean(FOV) = %.2f l/s\n', b*h*I_fov/Lfov*1e3);
% ---- sensitivity: one-at-a-time ranges (best case) ----
ybm = mean([cases{2,2:3}]); gbm = ybot-ybm;
fq = @(gb,mb,wt,cal,pl,dl,mw) b*(u_bot*gb*mb/(mb+1) + I_fov + u_top*(h-Lfov-gb) + wt*0.5*slope_top*(h-Lfov-gb)^2)*cal*pl*(1-2*dl/(b*(mw+1)));
q0 = fq(gbm,7,0.5,1,1,min(0.75*h,b/2),7);
sens = { 'bed position', fq(ybot-cases{2,3},7,0.5,1,1,min(0.75*h,b/2),7), fq(ybot-cases{2,2},7,0.5,1,1,min(0.75*h,b/2),7);
         'near-bed law', fq(gbm,4,0.5,1,1,min(0.75*h,b/2),7), fq(gbm,10,0.5,1,1,min(0.75*h,b/2),7);
         'top extrapolation', fq(gbm,7,0,1,1,min(0.75*h,b/2),7), fq(gbm,7,1,1,1,min(0.75*h,b/2),7);
         'magnification', fq(gbm,7,0.5,0.985,1,min(0.75*h,b/2),7), fq(gbm,7,0.5,1.015,1,min(0.75*h,b/2),7);
         'peak locking', fq(gbm,7,0.5,1,0.99,min(0.75*h,b/2),7), fq(gbm,7,0.5,1,1.01,min(0.75*h,b/2),7);
         'side-wall layer', fq(gbm,7,0.5,1,1,min(h,b/2),5), fq(gbm,7,0.5,1,1,min(0.5*h,b/2),9)};
fprintf('central Q = %.3f l/s; one-at-a-time half ranges:\n', q0*1e3);
for k=1:size(sens,1), fprintf('  %-18s %.3f .. %.3f l/s  (+-%.1f %%)\n', sens{k,1}, min(sens{k,2:3})*1e3, max(sens{k,2:3})*1e3, 50*abs(sens{k,3}-sens{k,2})/q0); end

%% 4. derived numbers with u_b (worksheet table "Experiment" and "Particles")
ub = mean(Q.best.ub); Qbest = mean(Q.best.Q);
eps_w = ub^3/D; tau_eta_w = sqrt(nu/eps_w); eta_w = (nu^3/eps_w)^0.25; v_Kw = (nu*eps_w)^0.25;
nd2 = struct('Q',Qbest,'Q_lo',prctile(Q.best.Q,2.5),'Q_hi',prctile(Q.best.Q,97.5),'Q_cons_lo',prctile(Q.conservative.Q,2.5),'Q_cons_hi',prctile(Q.conservative.Q,97.5), ...
   'ub',ub,'ReD',ub*D/nu,'Re_h',ub*h/nu,'Fr',ub/sqrt(c.g*h),'beta',D/h,'tau_p',tau_p,'ws',ws,'eps',eps_w,'tau_eta',tau_eta_w,'eta_K',eta_w,'v_K',v_Kw,'St_k',tau_p/tau_eta_w);
disp(nd2)
Ublk = ub/(1-D/h);
fprintf('blockage D/y0 = %.3f; blockage-corrected velocity %.4f m/s, Re = %.0f\n', D/h, Ublk, Ublk*D/nu);

%% 5. checks of the discharge and of the inflow (from the review, s9 parts 6-7)
zz = y + 0.060; low = y < 0.02;                % lower part of the FOV, below the velocity maximum, bed at -60 mm
cp = polyfit(log(zz(low)), log(u(low)), 1); fprintf('profile power law z^(1/m), lower FOV: 1/m = %.2f (m = %.1f)\n', cp(1), 1/cp(1));
rng(1);
for mlo = [4 3 2]
  yb = -0.063 + 0.006*rand(N,1); gb = ybot - yb; gt = h - Lfov - gb; mb = mlo + (10-mlo)*rand(N,1);
  Qm = b*(u_bot*gb.*mb./(mb+1) + I_fov + u_top*gt + rand(N,1).*0.5*pt(1).*gt.^2) .* (1+0.015*(2*rand(N,1)-1)) .* (1+0.01*(2*rand(N,1)-1)) .* ...
      (1 - 2*min((0.5+0.5*rand(N,1))*h, b/2)./(b*((5+4*rand(N,1))+1)));
  pr = prctile(Qm,[2.5 50 97.5])*1e3; fprintf('m in [%d,10]: Q median %.2f l/s, 95%% %.2f..%.2f\n', mlo, pr(2), pr(1), pr(3));
end
fprintf('Q with m = 3 fixed (others central): ratio to m = 7: %.3f\n', (u_bot*0.0228*3/4 + I_fov + u_top*(h-Lfov-0.0228))/(u_bot*0.0228*7/8 + I_fov + u_top*(h-Lfov-0.0228)));
% is the inflow turbulence real? (only the 8 px filter, as a raw check)
ubk = Bk.dispX*mag/dt; ubk(hypot(Bk.dispX,Bk.dispY)>8) = NaN;
fm = squeeze(mean(mean(ubk(10:55,5:80,:),1,'omitnan'),2,'omitnan'));
fprintf('bulk: frame-averaged u rms = %.2f mm/s; local u rms = %.2f mm/s; 0.1 px noise = %.2f mm/s\n', std(fm)*1e3, mean(std(ubk(10:55,5:80,:),0,3,'omitnan'),'all','omitnan')*1e3, 0.1*mag/dt*1e3);
s1 = squeeze(ubk(32,20,:)); s2 = squeeze(ubk(32,60,:)); gg = ~isnan(s1)&~isnan(s2);
fprintf('bulk: correlation of u over %.0f mm = %.2f\n', 40*16*mag*1e3, corr(s1(gg),s2(gg)));
clear ubk Bk
save([out 'A_inflow.mat'],'bprof','Ub','Vb','urb','vrb','uvb','okb','nb_t','U0','Ufov','nd','ub','Ublk','nd2','Q','cases','sens','q0', ...
     'y','u','ybot','ytop','I_fov','Lfov','u_bot','u_top','slope_top','-v7.3');
fprintf('hand-off: U0 = %.4f m/s, u_b = %.4f m/s, Q = %.3f l/s, Re_D(u_b) = %.0f\n', U0, ub, Qbest*1e3, ub*D/nu);

%% F15: empty-flume profiles and comparison with the flow around the cylinder
fl = @(F) flipud(F); Xf = fl(X); Yf = fl(Y); xv = X(1,:); yv = Y(:,1);
xl = [min(X(:)) max(X(:))]; yl = [min(Y(:)) max(Y(:))];
bp = bprof; nu_ = ub;   % worksheet normalisation: velocities / u_b
f = figure('Position',[0 0 1500 560]); tiledlayout(1,3,'TileSpacing','compact','Padding','compact');
nexttile; hold on; grid on; set(gca,'GridColor',[0.88 0.88 0.86],'GridAlpha',1);
fill([bp.U-bp.Ustd_x; flipud(bp.U+bp.Ustd_x)]/nu_,[bp.y; flipud(bp.y)],C{1},'FaceAlpha',0.15,'EdgeColor','none');
p1=plot(bp.U/nu_,bp.y,'-','Color',C{1});
[~,ixu] = min(abs(xv-(-0.85))); p2=plot(S.U(:,ixu)/nu_,yv,'-','Color',C{2});
[~,ixd] = min(abs(xv-2.5)); p3=plot(S.U(:,ixd)/nu_,yv,'-','Color',C{3});
xlabel('\langle u\rangle / u_b'); ylabel('y/D'); yline([-0.5 0.5],':','Color',ink2,'LineWidth',0.8,'HandleVisibility','off');
legend([p1 p2 p3],{'empty flume (x-averaged)',sprintf('with cylinder, x/D = %.2f',xv(ixu)),sprintf('with cylinder, x/D = %.2f',xv(ixd))},'Box','off','Location','northwest');
title('Approach flow vs. flow with cylinder');
nexttile; hold on; grid on; set(gca,'GridColor',[0.88 0.88 0.86],'GridAlpha',1);
plot(bp.urms/nu_,bp.y,'-','Color',C{1}); plot(bp.vrms/nu_,bp.y,'-','Color',C{2}); xlabel('rms / u_b'); legend({'u_{rms}','v_{rms}'},'Box','off'); title('Empty flume fluctuations');
nexttile; set(gca,'Color',nodata); hold on; F = fl(Ub)/nu_; pcolor(Xf,Yf,F); shading interp; colormap(gca,seq); cb=colorbar; cb.Label.String='\langle u\rangle / u_b';
axis image; xlim(xl); ylim(yl); xlabel('x/D'); title(sprintf('Empty flume mean field (N = %d)',nb_t));
plot(0.5*cos(th),0.5*sin(th),'--','Color',C{2},'LineWidth',1);
exportgraphics(f,[out 'F15_bulk_flow.png'],'Resolution',140); close(f);

%% F17: discharge construction, Monte Carlo distribution, sensitivity
fg = figure('Position',[0 0 1500 560]); tiledlayout(1,3,'TileSpacing','compact','Padding','compact');
nexttile; hold on; grid on; set(gca,'GridColor',[0.88 0.88 0.86],'GridAlpha',1);
ybm = mean([cases{2,2:3}]); gb = ybot - ybm; zz = linspace(0,1,40)';
patch([0 0 0.09 0.09]*1, [cases{1,2} cases{1,3} cases{1,3} cases{1,2}]*1e3, [0.85 0.85 0.83],'EdgeColor','none','FaceAlpha',0.6);
patch([0 0 0.09 0.09], [cases{2,2} cases{2,3} cases{2,3} cases{2,2}]*1e3, C{2},'EdgeColor','none','FaceAlpha',0.25);
p1 = plot(u, y*1e3, '-', 'Color', C{1});
p2 = plot(u_bot*zz.^(1/7), (ybm + zz*gb)*1e3, '--', 'Color', C{1});
gt = h - Lfov - gb; yt = linspace(ytop, ytop+gt, 20)'; p3 = plot(u_top + 0*yt, yt*1e3, ':', 'Color', C{1});
yline(ybm*1e3,'-','Color',C{2},'LineWidth',1.2); yline((ybm+h)*1e3,'-','Color',C{3},'LineWidth',1.2);
text(0.002,ybm*1e3+2,'bed (given: 60 mm below centre)','Color',ink2,'FontSize',9); text(0.002,(ybm+h)*1e3-3,'free surface','Color',ink2,'FontSize',9);
text(0.002,cases{1,3}*1e3-4,'gray: bed geometrically possible  |  orange: 60 ± 3 mm','Color',ink2,'FontSize',8.5);
xlim([0 0.09]); ylim([cases{1,2}*1e3-5, (ybm+h)*1e3+6]); xlabel('\langle u\rangle [m/s]'); ylabel('y relative to cylinder centre [mm]');
legend([p1 p2 p3],{'measured (empty flume)','near-bed power law','top extrapolation'},'Box','off','Location','west');
title('Depth profile used for the discharge');
nexttile; hold on;
histogram(Q.conservative.Q*1e3, 80,'Normalization','pdf','FaceColor',[0.7 0.7 0.68],'EdgeColor','none');
histogram(Q.best.Q*1e3, 80,'Normalization','pdf','FaceColor',C{2},'EdgeColor','none','FaceAlpha',0.8);
xline(b*h*I_fov/Lfov*1e3,'--','Color',ink2,'LineWidth',1.2);
legend({'bed anywhere feasible','bed 60 ± 3 mm below centre','naive b\cdoty_0\cdotmean(FOV)'},'Box','off','Location','northwest');
xlabel('Q [l/s]'); ylabel('PDF'); title('Monte Carlo distribution of Q'); box off
nexttile; hold on; names = sens(:,1); lo = (cell2mat(sens(:,2))-q0)/q0*100; hi = (cell2mat(sens(:,3))-q0)/q0*100;
[~,ord] = sort(abs(hi-lo));
for k=1:numel(ord), i = ord(k); plot([min(lo(i),hi(i)) max(lo(i),hi(i))],[k k],'-','Color',C{1},'LineWidth',8); end
xline(0,'-','Color',ink2,'LineWidth',0.8); set(gca,'YTick',1:numel(ord),'YTickLabel',names(ord)); xlabel('change of Q [%]');
title(sprintf('Sensitivity (central Q = %.2f l/s)', q0*1e3)); grid on; set(gca,'GridColor',[0.88 0.88 0.86],'GridAlpha',1); ylim([0.4 numel(ord)+0.6]);
exportgraphics(fg,[out 'F17_discharge.png'],'Resolution',140); close(fg);
disp('A2 done');
