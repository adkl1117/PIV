% A5  What if the frame rate is not 1 Hz? Is it the same through the whole record?
%     Member A, report chapter 4 (sampling rate) and chapter 5 (errors).
%   1. f_s = 1 Hz vs 2 Hz: only quantities that carry seconds change (St, shedding frequency,
%      vortex convection speed, record length). Everything built from single fields (means, rms,
%      profiles, L_r, POD modes, phase averages, Gamma, epsilon, Q) uses only dt = 3000 us. (from s10)
%   2. Phase step in sliding 100-sample windows (2 Hz would give ~0.24 cycles/sample, 1 Hz ~0.48),
%      and jumps in valid fraction / mean velocity that would mark run boundaries. (from s12)
% Reads   A/A_inflow.mat (U0, u_b, nb_t), B/B_stats.mat, B/B_velocity.mat, C/C_pod.mat, C/C_literature.mat
% Writes  A/A_fs.mat, A/N07_fs_sensitivity.png, A/fig_s12_fs_segments.png
clear; close all;
addpath(fullfile(fileparts(mfilename('fullpath')),'..','common'));
c = piv_cfg(); out = c.A;
I = load([c.A 'A_inflow.mat'],'U0','ub','nb_t'); S = load([c.B 'B_stats.mat'],'D','nu','Utop');
Lt = load([c.C 'C_literature.mat'],'lambda_mean','lambda_pod');
A = load([c.C 'C_pod.mat'],'phi','use','amp');
D = S.D; U0 = I.U0; h = c.h; ub = I.ub;
Ublk = ub/(1 - D/h); Utop = S.Utop;
frac = c.frac;                         % f/f_s = n + frac, sign fixed by vortex travel (A4)
lam_core = Lt.lambda_mean; lam_pod = Lt.lambda_pod;
Ncyl = numel(A.phi); Tbulk_1Hz = I.nb_t;      % s at 1 Hz
st = piv_style(); hex = st.hex;

%% 1. f_s = 1 Hz vs 2 Hz
refs = {'u_b', ub; 'U_0', U0; 'blockage-corrected', Ublk; 'gap (above cyl.)', Utop};
fprintf('ub %.4f  U0 %.4f  Ublk %.4f  Utop %.4f m/s; lambda core %.2f D, POD %.2f D\n', ub, U0, Ublk, Utop, lam_core, lam_pod);
for fs = [1 2]
  f = frac*fs; fprintf('\n===== f_s = %g Hz, n = 0 =====\n', fs);
  fprintf('f_shed = %.3f Hz, period %.2f s (%.2f samples)\n', f, 1/f, 1/frac);
  for k = 1:4, fprintf('St (%s) = %.3f\n', refs{k,1}, f*D/refs{k,2}); end
  fprintf('n = 1: f = %.2f Hz, St_blk = %.2f\n', (1+frac)*fs, (1+frac)*fs*D/Ublk);
  fprintf('Uc/U0 vortex cores = %.2f, phase velocity (POD) = %.2f\n', lam_core*D*f/U0, lam_pod*D*f/U0);
  fprintf('record: cyl %.1f min, bulk %.2f min, cycles %.0f\n', Ncyl/fs/60, Tbulk_1Hz/fs/60, Ncyl*frac);
  fprintf('amplitude e-fold %.2f s (0.88 cycles), a1 envelope 1/e %.1f s (3 cycles)\n', 1.85/fs, 6/fs);
end
fprintf('\nfor St_blk = 0.21 at 2 Hz the blockage-corrected velocity would have to be %.3f m/s (measured %.3f, x%.2f)\n', ...
  2*frac*D/0.21, Ublk, 2*frac*D/0.21/Ublk);
fprintf('f_s window for St_blk in [0.18 0.24], n = 0: %.2f - %.2f Hz\n', 0.18*Ublk/(frac*D), 0.24*Ublk/(frac*D));
C = cellfun(hex,{'#2a78d6','#eb6834','#1baf7a','#eda100'},'UniformOutput',false);
ink = hex('#52514e'); grid_c = [0.88 0.88 0.86];
fsv = linspace(0.3,3,400);
f1 = figure('Units','centimeters','Position',[2 2 24 9.5],'Color','w');
tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
nexttile; hold on
patch([fsv(1) fsv(end) fsv(end) fsv(1)],[0.18 0.18 0.24 0.24],hex('#1baf7a'),'FaceAlpha',0.13,'EdgeColor','none','DisplayName','plausible Strouhal number 0.18-0.24');
yline(0.215,':','Color',ink,'LineWidth',1,'DisplayName','Tremblay exp. 0.215');
plot(fsv, frac*fsv*D/Ublk,'-','Color',C{1},'LineWidth',2,'DisplayName','n = 0');
plot(fsv, (1+frac)*fsv*D/Ublk,'--','Color',C{1},'LineWidth',1.5,'DisplayName','n = 1');
xw = [0.18 0.24]*Ublk/(frac*D);
xline(xw,'-','Color',hex('#1baf7a'),'LineWidth',0.8,'HandleVisibility','off');
for fs = [1 2]
  s = frac*fs*D/Ublk; cc = C{1+(fs==2)};
  plot(fs, s,'o','MarkerSize',8,'MarkerFaceColor',cc,'MarkerEdgeColor','w','LineWidth',1.5,'HandleVisibility','off');
  if fs == 1, text(fs+0.08, s-0.045, sprintf('%g Hz: Strouhal number = %.3f', fs, s),'Color',ink,'FontSize',9);
  else, text(fs+0.1, s-0.06, {sprintf('%g Hz:', fs), sprintf('Strouhal number = %.3f', s)},'Color',ink,'FontSize',9); end
end
xlim([0.3 3]); ylim([0 0.8]); xlabel('assumed frame rate f_s [Hz]'); ylabel('Strouhal number = f D / U_{blk}');
title(sprintf('(a) Strouhal number vs f_s; window %.2f-%.2f Hz', xw)); grid on; set(gca,'GridColor',grid_c,'GridAlpha',1);
legend('Box','off','Location','southoutside','NumColumns',2);
nexttile; hold on
yline(1,'-','Color',ink,'LineWidth',0.8,'DisplayName','U_c = u_b');
plot(fsv, lam_core*D*frac*fsv/ub,'-','Color',C{1},'LineWidth',2,'DisplayName',sprintf('vortex cores (\\lambda = %.2f D)',lam_core));
plot(fsv, lam_pod*D*frac*fsv/ub,'-','Color',C{3},'LineWidth',2,'DisplayName',sprintf('POD phase velocity (\\lambda = %.2f D)',lam_pod));
cq = {C{1},C{3}}; lamq = [lam_core lam_pod];
for fs = [1 2]
  for q = 1:2
    vq = lamq(q)*D*frac*fs/ub;
    plot(fs, vq,'o','MarkerSize',8,'MarkerFaceColor',cq{q},'MarkerEdgeColor','w','LineWidth',1.5,'HandleVisibility','off');
    text(fs+0.07, vq, sprintf('%.2f',vq),'Color',ink,'FontSize',9);
  end
end
xline([1 2],':','Color',ink,'HandleVisibility','off');
xlim([0.3 3]); ylim([0 2.4]); xlabel('assumed frame rate f_s [Hz]'); ylabel('U_c / u_b  (n = 0)');
title('(b) convection speed in the formation region'); grid on; set(gca,'GridColor',grid_c,'GridAlpha',1);
legend('Box','off','Location','northwest');
exportgraphics(f1,[out 'N07_fs_sensitivity.png'],'Resolution',140); close(f1);

%% 2. is f_s the same throughout the record? (s12)
load([c.B 'B_velocity.mat'],'u');
phi = A.phi(:); use = A.use(:); nt = numel(phi);
dphi = angle(exp(1i*diff(phi))); g = use(1:end-1) & use(2:end);
stp = mod(-dphi,2*pi)/(2*pi);            % physical time runs with phi decreasing (A4)
stp(~g) = NaN;
Wn = 100; cw = (Wn/2):10:(nt-1-Wn/2); stepW = nan(size(cw)); Rw = stepW; nW = stepW;
for k = 1:numel(cw)
  idx = round(cw(k)-Wn/2+1):round(cw(k)+Wn/2); z = exp(2i*pi*stp(idx)); z = z(~isnan(z));
  nW(k) = numel(z); if nW(k) < 20, continue, end
  mz = mean(z); stepW(k) = mod(angle(mz),2*pi)/(2*pi); Rw(k) = abs(mz);
end
sv = stp(~isnan(stp));                   % only steps between two valid (amp > 0.5) samples
f2 = mean(sv>0.15 & sv<0.33); f1 = mean(sv>0.40 & sv<0.60); nvalid = numel(sv);
valid = squeeze(mean(~isnan(u),[1 2]));
umean = squeeze(mean(u,[1 2],'omitnan'));
amp = A.amp(:); if numel(amp) ~= nt, amp = nan(nt,1); end
clear u
J = @(s) jumpscore(s,50);
jv = J(valid); ju = J(umean); ja = J(amp);
fprintf('windows of %d samples: step per sample %.3f-%.3f cycles (median %.3f), resultant %.2f-%.2f\n', ...
  Wn, min(stepW), max(stepW), median(stepW,'omitnan'), min(Rw), max(Rw));
fprintf('single steps (%d valid of %d): %.1f %% in 0.40-0.60 (1 Hz-like), %.1f %% in 0.15-0.33 (2 Hz-like)\n', nvalid, numel(stp), 100*f1, 100*f2);
[pv,iv] = maxk(jv,5); [pu,iu] = maxk(ju,5);
fprintf('largest jumps, valid fraction: frames %s (score %s)\n', mat2str(iv'), mat2str(round(pv',1)));
fprintf('largest jumps, mean u:         frames %s (score %s)\n', mat2str(iu'), mat2str(round(pu',1)));
f = figure('Units','centimeters','Position',[2 2 24 16],'Color','w');
tiledlayout(4,1,'TileSpacing','compact');
nexttile; plot(cw,stepW,'k'); hold on; yline(0.24,'r--','2 Hz expected'); yline(0.48,'b--','1 Hz expected');
ylim([0 0.6]); ylabel('step / sample [cycles]'); title(sprintf('Shedding phase step in %d-sample windows',Wn)); grid on
nexttile; plot(valid,'Color',[0.3 0.3 0.3]); ylabel('valid fraction'); grid on
nexttile; plot(umean,'Color',[0.3 0.3 0.3]); ylabel('mean u (field)'); grid on
nexttile; plot(jv,'k'); hold on; plot(ju,'r'); ylabel('jump score'); xlabel('sample number');
legend('valid fraction','mean u','Location','best'); grid on
exportgraphics(f,[out 'fig_s12_fs_segments.png'],'Resolution',150); close(f);
save([out 'A_fs.mat'],'cw','stepW','Rw','valid','umean','jv','ju','ja','f1','f2','nvalid','xw');
disp('A5 done');

function s = jumpscore(x,L)
  x = x(:); n = numel(x); s = nan(n,1); r = 1.4826*median(abs(diff(x)-median(diff(x),'omitnan')),'omitnan')/sqrt(2);
  for i = L+1:n-L
    s(i) = abs(mean(x(i:i+L-1),'omitnan') - mean(x(i-L:i-1),'omitnan'))/(r/sqrt(L/2));
  end
end
