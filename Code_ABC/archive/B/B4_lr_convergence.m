% B4  Statistical convergence of the recirculation length L_r
%     Member B, report chapter 5 (errors of the mean field).
%   L_r from blocks of consecutive snapshots (10 ... 1280 fields) with two estimators: last zero
%   crossing, and first crossing downstream of the fixed gate x/D = 1.27 (where the full-record mean
%   centreline velocity has its minimum, B2) (from s7 part 5 and s9 part 2);
%   L_r along slightly displaced centrelines (the wake is shifted up by about 0.1 D, from r2_kolmo).
%   Block lengths in shedding cycles use frac = 0.478 cycles/sample (A4, alias order n = 0).
% Reads   B/B_stats.mat, B/B_velocity.mat, B/B_mean.mat, A/A_inflow.mat (U0)
% Writes  B/B_convergence.mat, B/N04_Lr_convergence.png
clear; close all;
addpath(fullfile(fileparts(mfilename('fullpath')),'..','..','common'));
c = piv_cfg(); out = c.B;
S = load([c.B 'B_stats.mat'],'X','Y','U','stat_ok'); M = load([c.B 'B_mean.mat'],'Lr');
I = load([c.A 'A_inflow.mat'],'U0'); U0 = I.U0;
load([c.B 'B_velocity.mat'],'u');
X = flipud(S.X); Y = flipud(S.Y); u = flipud(u); nt = size(u,3);
xv = X(1,:); yv = Y(:,1);
Lr = M.Lr - 0.5;                                     % from the rear surface
% centreline time series, interpolated to y = 0
[~,i0] = min(abs(yv)); if yv(i0)>0, i1=i0-1; else, i1=i0+1; end
w0 = abs(yv(i1))/(abs(yv(i0))+abs(yv(i1)));
ucl = squeeze(w0*u(i0,:,:) + (1-w0)*u(i1,:,:)); clear u
Ucl = interp1(yv, flipud(S.U), 0)/U0;               % mean field on y = 0 (NaN where statistics are not valid)

%% 1. block averages, last zero crossing (s7 part 5)
dnm = xv>0.5 & ~isnan(Ucl); xs = xv(dnm);
Nb = [10 20 40 80 160 320 640 1280];
for q = 1:numel(Nb)
  nbk = floor(nt/Nb(q)); lr = nan(nbk,1);
  for b = 1:nbk
    m = mean(ucl(:,(b-1)*Nb(q)+(1:Nb(q))),2,'omitnan')/U0; s = m(dnm);
    lr(b) = zero_cross(xs, s, 'last') - 0.5;
  end
  conv.N(q) = Nb(q); conv.mean(q) = mean(lr,'omitnan'); conv.std(q) = std(lr,'omitnan');
  conv.p05(q) = prctile(lr,5); conv.p95(q) = prctile(lr,95); conv.nb(q) = nbk;
end
disp('N | mean L_r | std   (last crossing, from rear surface)'); disp([conv.N; conv.mean; conv.std]);

%% 2. two estimators and a smoothed one (s9 part 2)
% Second estimator: first zero crossing downstream of a FIXED gate x/D = 1.27, the position of the
% minimum of the full-record mean centreline velocity (B2). It is not searched per block.
% T columns 2, 4, 6 and Lfull_c are measured from the cylinder CENTRE; subtract 0.5 for the rear surface.
x_gate = 1.27;
dn = find(xv>0.5); xs = xv(dn);
Lr_last  = @(s) zero_cross(xs, s, 'last');
Lr_first = @(s) zero_cross(xs(xs>x_gate), s(xs>x_gate), 'first');
Nb = [10 20 40 80 160 320]; T = zeros(numel(Nb),7);
for q = 1:numel(Nb)
  nbk = floor(nt/Nb(q)); L1 = nan(nbk,1); L2 = L1; L3 = L1;
  for b = 1:nbk
    s = mean(ucl(dn,(b-1)*Nb(q)+(1:Nb(q))),2,'omitnan')/U0;
    L1(b) = Lr_last(s); L2(b) = Lr_first(s);
    L3(b) = zero_cross(xs, smoothdata(s,'movmean',5,'omitnan'), 'last');
  end
  T(q,:) = [Nb(q) mean(L1,'omitnan') std(L1,'omitnan') mean(L2,'omitnan') std(L2,'omitnan') mean(L3,'omitnan') std(L3,'omitnan')];
end
Lfull_c = Lr_last(mean(ucl(dn,:),2,'omitnan')/U0);   % from the centre
fprintf('N | last: mean std | first after x/D = %.2f: mean std | smoothed-last: mean std   (all from rear surface)\n', x_gate);
disp(round([T(:,1) T(:,2:7)-[0.5 0 0.5 0 0.5 0]],3)); fprintf('full record Lr = %.3f (from rear surface)\n', Lfull_c-0.5);

%% 3. L_r along displaced centrelines (r2_kolmo)
yv0 = S.Y(:,1); xv0 = S.X(1,:); Lr_y = zeros(4,2); k = 0;
for y0 = [0 0.06 0.1 -0.06]
  Uc = interp1(yv0,S.U,y0); dd = xv0>0.5 & ~isnan(Uc);
  k = k+1; Lr_y(k,:) = [y0 zero_cross(xv0(dd), Uc(dd), 'last')-0.5];
  fprintf('Lr along y=%+.2f D: %.3f D (from rear surface)\n', y0, Lr_y(k,2));
end
save([out 'B_convergence.mat'],'conv','T','Lfull_c','Lr_y','x_gate');

%% N04: convergence of L_r
st = piv_style('lit'); C = st.C; ink2 = st.ink2; grid_c = st.grid_c;
ncy = T(:,1)'*c.frac;
f = figure('Position',[0 0 960 500]); hold on
fill([ncy fliplr(ncy)],[T(:,2)'-0.5-T(:,3)' fliplr(T(:,2)'-0.5+T(:,3)')],C{1},'FaceAlpha',0.15,'EdgeColor','none');
fill([ncy fliplr(ncy)],[T(:,4)'-0.5-T(:,5)' fliplr(T(:,4)'-0.5+T(:,5)')],C{2},'FaceAlpha',0.15,'EdgeColor','none');
plot(ncy,T(:,2)-0.5,'-o','Color',C{1},'MarkerFaceColor',C{1},'LineWidth',2);
plot(ncy,T(:,4)-0.5,'-s','Color',C{2},'MarkerFaceColor',C{2},'LineWidth',2);
yline(Lr,'--','Color',ink2,'LineWidth',1.2);
set(gca,'XScale','log','XGrid','on','YGrid','on','GridColor',grid_c,'GridAlpha',1);
xlabel(sprintf('block length [shedding cycles]  (sample number \\times %.2f, assumes n = 0)',c.frac)); ylabel('L_r / D  (from rear surface)');
legend({'\pm1 std, last zero crossing',sprintf('\\pm1 std, first crossing after x/D = %.2f',x_gate),'block mean, last zero crossing', ...
  sprintf('block mean, first crossing after x/D = %.2f (fixed gate)',x_gate),sprintf('full record: %.2f D',Lr)},'Location','northeast');
title('L_r from blocks of consecutive snapshots: the short-block bias depends on the estimator');
exportgraphics(f,[out 'N04_Lr_convergence.png'],'Resolution',140); close(f);
disp('B4 done');
