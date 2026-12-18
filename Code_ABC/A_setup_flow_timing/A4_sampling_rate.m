% A4  Sampling rate, aliasing and Strouhal number
%     Member A, report chapter 4 ("Sampling rate and Strouhal number", after C's POD phase).
%   The 4069 fields are not time-resolved. The shedding phase (POD modes 1-2, from C1) advances by
%   about -172 deg per sample, so the shedding frequency is aliased: f/f_s = n + 0.478.
%   1. spectra at probes and of the POD coefficients, autocorrelation, phase step (from s4)
%   2. direction of vortex travel in the phase bins -> sign of the alias (from s9 part 1)
%   3. demodulated spectrum and Strouhal numbers for the assumed f_s = 1 Hz (from s6 part 4)
%   f_s = 1 Hz is the group's estimate, not verified: everything in seconds depends on it.
% Reads   B/B_stats.mat, B/B_velocity.mat, A/A_inflow.mat (U0, u_b), C/C_pod.mat, C/C_literature.mat (trk)
% Writes  A/A_timing.mat, A/F13_spectra.png, A/F18_timing_check.png
clear; close all;
addpath(fullfile(fileparts(mfilename('fullpath')),'..','common'));
c = piv_cfg(); out = c.A;
S = load([c.B 'B_stats.mat'],'X','Y','D','Utop'); load([c.B 'B_velocity.mat'],'u','v');
I = load([c.A 'A_inflow.mat'],'U0','ub','nb_t'); U0 = I.U0; ub = I.ub;
A = load([c.C 'C_pod.mat'],'a','lam50','phi','use','nbin');
Lt = load([c.C 'C_literature.mat'],'trk');
X = S.X; Y = S.Y; D = S.D; h = c.h; xv = X(1,:); yv = Y(:,1);
st = piv_style(); C = st.C; ink2 = st.ink2;

%% 1. spectra (cycles per sample: the acquisition rate is unknown)
a = A.a;
probes = [1.0 0.0; 1.5 0.0; 2.0 0.0; 2.5 0.0; 1.5 0.5; 2.0 -0.5; -0.7 1.2];
nfft = 512; w = 0.5-0.5*cos(2*pi*(0:nfft-1)'/(nfft-1));
spec.f = (0:nfft/2)'/nfft; spec.xy = probes; spec.valid = zeros(size(probes,1),1);
spec.Pu = zeros(nfft/2+1,size(probes,1)); spec.Pv = spec.Pu;
for i=1:size(probes,1)
  [~,ix] = min(abs(xv-probes(i,1))); [~,iy] = min(abs(yv-probes(i,2)));
  for comp=1:2
    if comp==1, s_ = squeeze(u(iy,ix,:)); else, s_ = squeeze(v(iy,ix,:)); end
    spec.valid(i) = mean(~isnan(s_));
    s_ = fillmissing(s_,'linear','EndValues','nearest'); s_ = s_-mean(s_);
    P = welch_psd(s_,nfft,w);
    if comp==1, spec.Pu(:,i)=P; else, spec.Pv(:,i)=P; end
  end
  spec.xy(i,:) = [xv(ix) yv(iy)];
end
clear u v
spec.Pa1 = welch_psd(a(:,1)-mean(a(:,1)),nfft,w); spec.Pa3 = welch_psd(a(:,3)-mean(a(:,3)),nfft,w);
[~,j] = max(spec.Pa1(3:end)); fa = spec.f(j+2);
fprintf('Apparent peak of a1: %.4f cycles/sample\n', fa);
fsh_exp = 0.21*U0/D; fprintf('Expected shedding f (St=0.21): with U0 %.3f Hz; with Utop %.3f Hz\n', fsh_exp, 0.21*S.Utop/D);
ac = zeros(8,1); for Lg=1:8, ac(Lg) = corr(a(1:end-Lg,1),a(1+Lg:end,1)); end
fprintf('a1 autocorr lags 1..8: %s\n', mat2str(round(ac',3)));
dphi = angle(exp(1i*diff(A.phi))); dphi_use = dphi(A.use(1:end-1)&A.use(2:end));
fprintf('Phase step per sample: median %.1f deg, circular-mean %.1f deg, std %.1f deg\n', median(dphi_use)*180/pi, angle(mean(exp(1i*dphi_use)))*180/pi, std(dphi_use)*180/pi);

%% 2. direction of vortex travel -> sign of the phase step (s9 part 1)
trk = Lt.trk; nb = A.nbin;
for sg = [-1 1]
  t = trk(trk(:,2)==sg & trk(:,3)>0.8,:); xb = nan(nb,1);
  for b = 1:nb, q = t(t(:,1)==b,:); if ~isempty(q), [~,j] = max(abs(q(:,5))); xb(b) = q(j,3); end, end
  dx = diff(xb); fprintf('sign %+d: core x per bin %s\n', sg, mat2str(round(xb',2)));
  fprintf('   median dx per +1 bin = %.3f D  (>0: vortices move downstream as phi increases)\n', median(dx(abs(dx)<0.5),'omitnan'));
end
g = A.use(1:end-1) & A.use(2:end); m = angle(mean(exp(1i*dphi(g))));
fprintf('circular-mean phase step per sample = %.2f deg (resultant length %.2f)\n', m*180/pi, abs(mean(exp(1i*dphi(g)))));
fprintf('  -> if phi increases in physical time: frac(f/fs) = %.4f\n', mod(m,2*pi)/(2*pi));
fprintf('  -> if phi decreases in physical time: frac(f/fs) = %.4f   (used: piv_cfg frac = %.4f)\n', mod(-m,2*pi)/(2*pi), c.frac);

%% 3. assumed frame rate f_s = 1 Hz (s6 part 4)
fs = c.fs;
lam = A.lam50; n = (0:size(a,1)-1)';
z = (a(:,1)/sqrt(2*lam(1)) + 1i*a(:,2)/sqrt(2*lam(2))) .* (-1).^n;   % demodulate by f_s/2
nfft = 128; w = 0.5-0.5*cos(2*pi*(0:nfft-1)'/(nfft-1)); nseg = floor((numel(z)-nfft)/(nfft/2))+1;
nz = 32*nfft; P = zeros(nz,1);
for k=1:nseg, seg = (z((k-1)*nfft/2+(1:nfft)) - mean(z)).*w; F = fft(seg,nz); P = P + abs(F).^2; end
P = fftshift(P)/nseg; df = ((-nz/2):(nz/2-1))'/nz;               % offset delta from f_s/2, cycles/sample
win = abs(df) <= 0.1; Pw = P(win) - min(P(win)); dw = df(win);
delta = sum(dw.*Pw)/sum(Pw);                                    % centroid
bw = 2*sqrt(sum((dw-delta).^2.*Pw)/sum(Pw));                    % 2 x rms spread (includes window broadening)
delta_ph = abs(angle(mean(exp(1i*dphi_use))))/(2*pi) - 0.5;     % phase-step estimate as an independent check
fprintf('phase-step estimate: |delta| = %.4f cycles/sample\n', abs(delta_ph));
fprintf('demodulated spectrum centroid |delta| = %.4f cycles/sample, 2-sigma spread %.4f\n', abs(delta), bw);
fprintf('  cross-check only: the spectrum alone gives f/f_s = %.3f or %.3f (its sign is not resolved)\n', 0.5-abs(delta), 0.5+abs(delta));
% selected branch: f/f_s = n + frac from the phase step, sign from the vortex travel (part 2), n = 0
fsh = c.frac*fs;
St_ub = fsh*D/ub; St_U0 = fsh*D/U0; St_gap = fsh*D/S.Utop; St_blk = St_ub*(1-D/h);
fprintf('selected: f_s = %g Hz, n = 0 -> f_shed = %.3f Hz, period %.2f s (%.2f samples)\n', fs, fsh, 1/fsh, 1/c.frac);
fprintf('St based on u_b: %.3f; on U0: %.3f; on gap velocity: %.3f; blockage-corrected (u_b/(1-beta)): %.3f\n', St_ub, St_U0, St_gap, St_blk);
fprintf('St spread from spectral width: +-%.3f\n', 0.5*bw*fs*D/ub);
for k = 1:2, fprintf('alias n=%d: f = %.2f Hz -> St(u_b) = %.2f, St_blk = %.2f\n', k, (k+c.frac)*fs, (k+c.frac)*fs*D/ub, (k+c.frac)*fs*D/ub*(1-D/h)); end
for k=0:2, fprintf('St_blk=0.21 would need f_s = %.3f Hz (n=%d)\n', 0.21*ub/(1-D/h)/D/(k+c.frac), k); end
fprintf('record length at %g Hz: cyl %.1f min, bulk %.1f min; shedding cycles in record: %.0f\n', fs, size(a,1)/fs/60, I.nb_t/fs/60, size(a,1)*c.frac);
T = struct('fs',fs,'delta',delta,'bw',bw,'fsh',fsh,'St_ub',St_ub,'St_U0',St_U0,'St_gap',St_gap,'St_blk',St_blk,'P',P,'df',df);
save([out 'A_timing.mat'],'spec','fa','fsh_exp','ac','dphi','dphi_use','T');

%% F13: spectra and autocorrelation
f = figure('Position',[0 0 1500 520]); tiledlayout(1,3,'TileSpacing','compact','Padding','compact');
sp = spec; nexttile; hold on
for i=1:4, semilogy(sp.f,sp.Pv(:,i)/ub^2,'-','Color',C{i},'LineWidth',1.5); end
set(gca,'YScale','log'); xlabel('f / f_s  [cycles per sample]'); ylabel('PSD of v / u_b^2'); grid on; set(gca,'GridColor',[0.88 0.88 0.86],'GridAlpha',1);
legend(arrayfun(@(i) sprintf('(%.2f, %.2f)',sp.xy(i,1),sp.xy(i,2)),1:4,'UniformOutput',false),'Box','off','Location','southwest');
title('Spectra of v on the centreline (x/D, y/D)'); xlim([0 0.5]);
nexttile; hold on; semilogy(sp.f,sp.Pa1,'-','Color',C{1},'LineWidth',1.5); semilogy(sp.f,sp.Pa3,'-','Color',C{2},'LineWidth',1.5); set(gca,'YScale','log');
xlabel('f / f_s'); ylabel('PSD'); legend({'a_1','a_3'},'Box','off','Location','southwest'); title('Spectra of POD coefficients'); grid on; xlim([0 0.5]);
set(gca,'GridColor',[0.88 0.88 0.86],'GridAlpha',1);
nexttile; hold on; stem(1:8,ac,'filled','Color',C{1},'MarkerSize',5,'LineWidth',1.5); yline(0,'-','Color',ink2,'LineWidth',0.8);
xlabel('lag [samples]'); ylabel('autocorrelation of a_1'); title('Sign flips every sample: shedding near f_s/2'); ylim([-1 1]); box off
exportgraphics(f,[out 'F13_spectra.png'],'Resolution',140); close(f);

%% F18: timing check
fg = figure('Position',[0 0 1500 520]); tiledlayout(1,3,'TileSpacing','compact','Padding','compact');
nexttile; hold on
semilogy(sp.f*fs, sp.Pa1, '-', 'Color', C{1}, 'LineWidth', 1.5); set(gca,'YScale','log');
xline(fsh,'--','Color',C{2},'LineWidth',1.2); xlabel(sprintf('f [Hz]  (f_s = %g Hz assumed)',fs)); ylabel('PSD of a_1'); xlim([0 0.5*fs]);
title(sprintf('a_1 spectrum on an assumed %g Hz time axis',fs)); grid on; set(gca,'GridColor',[0.88 0.88 0.86],'GridAlpha',1);
nexttile; plot(df*fs*1e3, P/max(P), '-', 'Color', C{1}); hold on; xline(delta*fs*1e3,'--','Color',C{2},'LineWidth',1.2);
xlim([-100 100]*fs); xlabel('offset from f_s/2 [mHz]'); ylabel('normalised PSD'); title(sprintf('Demodulated a_1 + i a_2: centroid %+.1f mHz, spread ±%.1f mHz', delta*fs*1e3, bw*fs*1e3));
grid on; set(gca,'GridColor',[0.88 0.88 0.86],'GridAlpha',1);
nexttile; hold on; cats = {'u_b','u_b/(1-D/y_0)','U_0 (bulk at cyl.)','gap velocity'}; vals = [mean(St_ub) mean(St_blk) mean(St_U0) mean(St_gap)];
patch([0.18 0.24 0.24 0.18],[0.4 0.4 4.6 4.6],C{3},'EdgeColor','none','FaceAlpha',0.15);
for k=1:4, plot(vals(k),k,'o','MarkerFaceColor',C{1},'MarkerEdgeColor','w','MarkerSize',9); text(vals(k)+0.01,k,sprintf('%.3f',vals(k)),'FontSize',9,'Color',ink2); end
set(gca,'YTick',1:4,'YTickLabel',cats); xlim([0.1 max(0.35, max(vals)+0.06)]); ylim([0.4 4.6]); xlabel('Strouhal number = f D / U_{ref}');
title(sprintf('Strouhal number for f_s = %g Hz (band: 0.18-0.24)',fs)); grid on; set(gca,'GridColor',[0.88 0.88 0.86],'GridAlpha',1);
exportgraphics(fg,[out 'F18_timing_check.png'],'Resolution',140); close(fg);
disp('A4 done');
