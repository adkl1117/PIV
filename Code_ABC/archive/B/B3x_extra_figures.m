% B3x  ARCHIVED extra figures of Part B (not in the report or the talk; kept so nothing is lost)
%   F06 TKE production (in-plane terms) + skewness of u' and v'
%   V01 statistics threshold vf >= 0.5 (used) vs vf >= 0.4 (relaxed)
%   Moved out of B3_figures.m because of the 5-minute presentation limit. Run by hand after run_all:
%       run_step('archive/B/B3x_extra_figures')
% Reads   B/B_stats.mat, B/B_velocity.mat, A/A_inflow.mat (u_b)
% Writes  B/F06_production_skewness.png, B/V01_mean_vf04_vs_vf05.png
clear; close all;
addpath(fullfile(fileparts(mfilename('fullpath')),'..','..','common'));
c = piv_cfg(); fig = c.B;
S = load([c.B 'B_stats.mat']); I = load([c.A 'A_inflow.mat'],'ub');
load([c.B 'B_velocity.mat'],'u','v');
Uref = I.ub; D = S.D;
% ---- quantities only these figures need (formerly computed in B1) ----
up_ = u - S.U; vp_ = v - S.V;          % S.U, S.V are NaN where stat_ok is false
Su = mean(up_.^3,3,'omitnan')./S.uu.^1.5; Sv = mean(vp_.^3,3,'omitnan')./S.vv.^1.5;
clear up_ vp_
[dUdx,~] = gradient(S.U,S.hx,S.hy*S.sy); [~,dUdy] = gradient(S.U,S.hx,S.hy*S.sy);
[dVdx,~] = gradient(S.V,S.hx,S.hy*S.sy); [~,dVdy] = gradient(S.V,S.hx,S.hy*S.sy);
Prod = -(S.uu.*dUdx + S.uv.*(dUdy+dVdx) + S.vv.*dVdy);   % in-plane TKE production
% ---- flip to Y increasing (meshgrid form) ----
fl = @(F) flipud(F);
X = fl(S.X); Y = fl(S.Y); vf = fl(S.vf); ok = fl(S.stat_ok);
Pr = fl(Prod)*D/Uref^3; Su = fl(Su); Sv = fl(Sv);
xl = [min(X(:)) max(X(:))]; yl = [min(Y(:)) max(Y(:))];
st = piv_style(); ink = st.ink; nodata = st.nodata; seq = st.seq; div = st.div; cyl = st.cyl;

%% F06: production + skewness
f = figure('Position',[0 0 1500 520]); tiledlayout(1,3,'TileSpacing','compact','Padding','compact');
nexttile; set(gca,'Color',nodata); hold on; F=Pr; F(~ok)=NaN; pcolor(X,Y,F); shading interp; colormap(gca,div); caxis([-2 2]);
cb=colorbar; cb.Label.String='P_k D / u_b^3'; cyl(); axis image; xlim(xl); ylim(yl); xlabel('x/D'); ylabel('y/D'); title('TKE production (in-plane terms)');
nexttile; set(gca,'Color',nodata); hold on; F=Su; F(~ok)=NaN; pcolor(X,Y,F); shading interp; colormap(gca,div); caxis([-1.5 1.5]);
cb=colorbar; cb.Label.String='S_u'; cyl(); axis image; xlim(xl); ylim(yl); xlabel('x/D'); title('Skewness of u''');
nexttile; set(gca,'Color',nodata); hold on; F=Sv; F(~ok)=NaN; pcolor(X,Y,F); shading interp; colormap(gca,div); caxis([-1.5 1.5]);
cb=colorbar; cb.Label.String='S_v'; cyl(); axis image; xlim(xl); ylim(yl); xlabel('x/D'); title('Skewness of v''');
exportgraphics(f,[fig 'F06_production_skewness.png'],'Resolution',140); close(f);

%% V01: statistics threshold vf >= 0.5 (used) vs vf >= 0.4 (relaxed), from s11
thr = 0.4; mc = fl(S.mask_cyl);
u = flip(u,1)/Uref; v = flip(v,1)/Uref;
ok5 = vf >= 0.5 & ~mc; ok4 = vf >= thr & ~mc; gained = ok4 & ~ok5;
fprintf('points kept: vf>=0.5 %d, vf>=%.1f %d (+%d)\n', nnz(ok5), thr, nnz(ok4), nnz(gained));
Umv = mean(u,3,'omitnan'); Vmv = mean(v,3,'omitnan'); clear u v
org = st.hex('#eb6834');
f = figure('Position',[0 0 1700 640]); tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
oks = {ok5, ok4}; ttl = {'vf \geq 0.5 (current report)', sprintf('vf \\geq %.1f (relaxed)', thr)};
for q = 1:2
  ax = nexttile; set(ax,'Color',nodata); hold on
  M = hypot(Umv,Vmv); M(~oks{q}) = NaN; pcolor(X,Y,M); shading interp; colormap(ax,seq); caxis([0 2]);
  U2 = Umv; V2 = Vmv; U2(~oks{q}|isnan(U2)) = 0; V2(~oks{q}|isnan(V2)) = 0;
  hs = streamslice(X,Y,U2,V2,2.2); set(hs,'Color',[ink 0.75],'LineWidth',0.6);
  Uz = Umv; Uz(~oks{q}) = NaN; contour(X,Y,Uz,[0 0],'--','Color',org,'LineWidth',1.4);
  if q == 2, contour(X,Y,double(gained),[0.5 0.5],'-','Color',[0.55 0.2 0.7],'LineWidth',1.1); end
  cyl(); axis image; xlim(xl); ylim(yl); xlabel('x/D'); ylabel('y/D');
  title(['Time-averaged |U|/u_b and streamlines, ' ttl{q}]);
end
cb = colorbar; cb.Layout.Tile = 'east'; cb.Label.String = '|\langle U\rangle| / u_b';
text(xl(1)+0.1, yl(2)-0.07, sprintf('purple outline: %d grid points added by vf \\geq %.1f (rms there likely biased low)', nnz(gained), thr), ...
     'Color','w','FontSize',9.5,'FontWeight','bold');
exportgraphics(f,[fig 'V01_mean_vf04_vs_vf05.png'],'Resolution',130); close(f);
disp('B3x archived figures done');
