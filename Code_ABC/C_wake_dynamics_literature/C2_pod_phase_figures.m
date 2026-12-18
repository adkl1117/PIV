% C2  Figures of the POD and the shedding cycle
%     Member C, report chapter 4 (unsteady wake).
%   F10 modal energy and phase portrait, F11 modes 1-6, F12 12-bin phase-averaged vorticity,
%   F12b GIF of F12, V02 one shedding cycle in 8 phases (valid fraction >= 0.4), V02b GIF of 24 phases.
%   Tiles and frames run with DECREASING phi, which is physical time (A4: vortex cores move
%   upstream as phi increases).
% Reads   B/B_stats.mat, B/B_velocity.mat, C/C_pod.mat, A/A_inflow.mat (u_b)
% Writes  C/F10_pod_energy.png, C/F11_pod_modes.png, C/F12_phase_averaged_vorticity.png,
%         C/F12b_phase_animation.gif, C/V02_shedding_cycle_8phases.png, C/V02b_shedding_cycle.gif
clear; close all;
addpath(fullfile(fileparts(mfilename('fullpath')),'..','common'));
c = piv_cfg(); fig = c.C;
S = load([c.B 'B_stats.mat']); A = load([c.C 'C_pod.mat']);
I = load([c.A 'A_inflow.mat'],'ub'); Uref = I.ub; D = S.D;   % worksheet normalisation: velocities / u_b
st = piv_style(); C = st.C; ink = st.ink; ink2 = st.ink2; nodata = st.nodata; seq = st.seq; div = st.div; th = st.th; cyl = st.cyl;
fl = @(F) flipud(F);
X = fl(S.X); Y = fl(S.Y);
xl = [min(X(:)) max(X(:))]; yl = [min(Y(:)) max(Y(:))];

%% F10: POD energy and phase portrait
f = figure('Position',[0 0 1500 500]); tiledlayout(1,3,'TileSpacing','compact','Padding','compact');
nexttile; en = A.en_all; bar(1:20,100*en(1:20),0.7,'FaceColor',C{1},'EdgeColor','none'); hold on
ylabel('energy fraction [%]'); xlabel('mode index'); title('POD modal energy'); box off
nexttile; plot(1:200,100*cumsum(en(1:200)),'-','Color',C{1}); xlabel('number of modes'); ylabel('cumulative energy [%]'); grid on; title('Cumulative energy'); ylim([0 100]);
set(gca,'GridColor',[0.88 0.88 0.86],'GridAlpha',1);
nexttile; a = A.a; l = A.lam50; hold on
scatter(a(~A.use,1)/sqrt(2*l(1)),a(~A.use,2)/sqrt(2*l(2)),8,[0.75 0.75 0.73],'filled');
scatter(a(A.use,1)/sqrt(2*l(1)),a(A.use,2)/sqrt(2*l(2)),8,C{1},'filled','MarkerFaceAlpha',0.45);
plot(cos(th),sin(th),'--','Color',ink2,'LineWidth',1); axis equal; box off
xlabel('a_1 / \surd(2\lambda_1)'); ylabel('a_2 / \surd(2\lambda_2)'); title('Phase portrait of modes 1-2 (gray: excluded, r < 0.5)');
exportgraphics(f,[fig 'F10_pod_energy.png'],'Resolution',140); close(f);

%% F11: POD modes 1-6 (vorticity of mode + vectors)
f = figure('Position',[0 0 1500 980]); tiledlayout(2,3,'TileSpacing','compact','Padding','compact');
for k=1:6
  mu_ = fl(A.modes(:,:,1,k)); mv_ = fl(A.modes(:,:,2,k)); mm = ~isnan(mu_);
  [dvx,~]=gradient(mv_,X(1,2)-X(1,1),Y(2,1)-Y(1,1)); [~,duy]=gradient(mu_,X(1,2)-X(1,1),Y(2,1)-Y(1,1)); w=dvx-duy; w(~mm)=NaN;
  w = w/max(abs(w(:)),[],'omitnan');
  nexttile; set(gca,'Color',nodata); hold on; pcolor(X,Y,w); shading interp; colormap(gca,div); caxis([-1 1]);
  s=3; quiver(X(1:s:end,1:s:end),Y(1:s:end,1:s:end),mu_(1:s:end,1:s:end),mv_(1:s:end,1:s:end),1.2,'Color',[ink 0.7],'LineWidth',0.5);
  cyl(); axis image; xlim(xl); ylim(yl); xlabel('x/D'); ylabel('y/D'); title(sprintf('POD mode %d  (%.1f %% energy)',k,100*en(k)));
end
cb = colorbar; cb.Layout.Tile='east'; cb.Label.String = 'normalised mode vorticity';
exportgraphics(f,[fig 'F11_pod_modes.png'],'Resolution',140); close(f);

%% F12: phase-averaged vorticity (12 phases), time = decreasing phi
ordT = A.nbin:-1:1;
f = figure('Position',[0 0 1800 1060]); tl = tiledlayout(3,4,'TileSpacing','tight','Padding','compact');
title(tl,'Time runs left to right, top to bottom (\phi decreasing; the sign of the POD phase is arbitrary)','FontSize',11);
for b=ordT
  w = fl(A.Wph(:,:,b))*D/Uref; up=fl(A.Uph(:,:,b))/Uref; vp=fl(A.Vph(:,:,b))/Uref;
  nexttile; set(gca,'Color',nodata); hold on; pcolor(X,Y,w); shading interp; colormap(gca,div); caxis([-10 10]);
  s=3; quiver(X(1:s:end,1:s:end),Y(1:s:end,1:s:end),up(1:s:end,1:s:end),vp(1:s:end,1:s:end),1.2,'Color',[ink 0.65],'LineWidth',0.45);
  cyl(); axis image; xlim(xl); ylim(yl); set(gca,'FontSize',8);
  title(sprintf('\\phi = %d° (n = %d)', round(-180+(b-0.5)*360/A.nbin), A.nph(b)),'FontSize',9);
end
cb = colorbar; cb.Layout.Tile='east'; cb.Label.String='\langle\omega_z\rangle_\phi D / u_b';
exportgraphics(f,[fig 'F12_phase_averaged_vorticity.png'],'Resolution',130); close(f);

%% F12b: GIF animation of the phase average
gif = [fig 'F12b_phase_animation.gif'];
f = figure('Position',[0 0 900 640],'Color','w');
for b=ordT
  clf; w = fl(A.Wph(:,:,b))*D/Uref; up=fl(A.Uph(:,:,b))/Uref; vp=fl(A.Vph(:,:,b))/Uref;
  ax=axes; set(ax,'Color',nodata); hold on; pcolor(X,Y,w); shading interp; colormap(div); caxis([-10 10]); cb=colorbar; cb.Label.String='\omega_z D/u_b';
  up2=up; vp2=vp; up2(isnan(up2))=0; vp2(isnan(vp2))=0; hs=streamslice(X,Y,up2,vp2,1.6); set(hs,'Color',[ink 0.6],'LineWidth',0.6);
  cyl(); axis image; xlim(xl); ylim(yl); xlabel('x/D'); ylabel('y/D'); title(sprintf('Phase-averaged vorticity, \\phi = %d°  (time: \\phi decreasing)', round(-180+(b-0.5)*360/A.nbin)));
  drawnow; fr = getframe(f); [im,map] = rgb2ind(fr.cdata,256,'nodither');
  if b==ordT(1), imwrite(im,map,gif,'gif','LoopCount',inf,'DelayTime',0.25); else, imwrite(im,map,gif,'gif','WriteMode','append','DelayTime',0.25); end
end
close(f);

%% V02 / V02b: one full shedding cycle with the relaxed threshold vf >= 0.4 (from s11)
load([c.B 'B_velocity.mat'],'u','v');
thr = 0.4; vf = fl(S.vf); mc = fl(S.mask_cyl);
u = flip(u,1)/Uref; v = flip(v,1)/Uref;
hx = X(1,2)-X(1,1); hy = Y(2,1)-Y(1,1);
phi = A.phi(:); use = A.use(:);
nb8 = 8; [W8, U8, V8, n8, L8] = phase_avg(u, v, phi, use, nb8, thr, mc, hx, hy);
% time direction: track the largest shed core (lambda2 < 0) of each sign downstream of x = 0.7 D
% and order the bins so that the cores travel downstream.
xs = nan(nb8,2); t2 = lam_thr(L8);
for b = 1:nb8
  for sgn = [1 2]
    w = W8(:,:,b); core = L8(:,:,b) < -t2 & X > 0.7;
    if sgn == 1, core = core & w < 0; else, core = core & w > 0; end
    rp = regionprops(core, 'Area', 'Centroid');
    if ~isempty(rp), [~,j] = max([rp.Area]); xs(b,sgn) = interp1(1:size(X,2), X(1,:), rp(j).Centroid(1)); end
  end
end
stp = diff(xs([1:end 1],:)); stp = stp(abs(stp) < 0.5);     % ignore births/exits
if median(stp,'omitnan') < 0, ord8 = nb8:-1:1; tdir = -1; else, ord8 = 1:nb8; tdir = 1; end
dirs = {'decreasing','increasing'};
fprintf('core x/D per phi-bin (upper; lower):\n%s\n%s\nmedian step %.3f D per bin -> time runs with %s phi\n', ...
  mat2str(round(xs(:,1)',2)), mat2str(round(xs(:,2)',2)), median(stp,'omitnan'), dirs{(tdir>0)+1});
f = figure('Position',[0 0 1900 790]); tl = tiledlayout(2,4,'TileSpacing','compact','Padding','compact');
for k = 1:nb8
  b = ord8(k);
  ax = nexttile; set(ax,'Color',nodata); hold on
  pcolor(X,Y,W8(:,:,b)); shading interp; colormap(ax,div); caxis([-10 10]);
  contour(X,Y,L8(:,:,b),[-1 -1]*lam_thr(L8),'-','Color',ink,'LineWidth',0.8);
  s = 3; quiver(X(1:s:end,1:s:end),Y(1:s:end,1:s:end),U8(1:s:end,1:s:end,b),V8(1:s:end,1:s:end,b),1.1,'Color',[ink 0.55],'LineWidth',0.4);
  cyl(); axis image; xlim(xl); ylim(yl); set(ax,'FontSize',8.5);
  title(sprintf('t/T = %d/8   (\\phi = %d°, n = %d)', k-1, round(-180+(b-0.5)*360/nb8), n8(b)),'FontSize',10);
  if k > 4, xlabel('x/D'); end
  if mod(k,4) == 1, ylabel('y/D'); end
end
cb = colorbar; cb.Layout.Tile = 'east'; cb.Label.String = '\langle\omega_z\rangle_\phi D / u_b';
tl.Title.String = 'One complete Karman shedding cycle (phase-averaged vorticity)'; tl.Title.FontSize = 13;
tl.Subtitle.String = { ...
  'Phase from POD modes 1-2 (snapshots with amplitude r > 0.5); time direction set by the downstream travel of the vortex cores.', ...
  sprintf(['Blue = clockwise (upper shear layer), red = anticlockwise (lower). Black lines: vortex cores (\\lambda_2 < 0). ', ...
  'Arrows: lab-frame velocity. Gray: < %d %% valid samples in the phase bin.'], round(100*thr))};
tl.Subtitle.FontSize = 9.5; tl.Subtitle.Color = ink2;
exportgraphics(f,[fig 'V02_shedding_cycle_8phases.png'],'Resolution',120); close(f);
nb24 = 24; [W24, U24, V24, n24] = phase_avg(u, v, phi, use, nb24, thr, mc, hx, hy);
gif = [fig 'V02b_shedding_cycle.gif'];
f = figure('Position',[0 0 900 620],'Color','w');
for k = 1:nb24
  if tdir > 0, b = k; else, b = nb24 + 1 - k; end
  clf; ax = axes; set(ax,'Color',nodata); hold on
  pcolor(X,Y,W24(:,:,b)); shading interp; colormap(div); caxis([-10 10]);
  cb = colorbar; cb.Label.String = '\langle\omega_z\rangle_\phi D/u_b';
  s = 3; quiver(X(1:s:end,1:s:end),Y(1:s:end,1:s:end),U24(1:s:end,1:s:end,b),V24(1:s:end,1:s:end,b),1.1,'Color',[ink 0.55],'LineWidth',0.4);
  cyl(); axis image; xlim(xl); ylim(yl); xlabel('x/D'); ylabel('y/D');
  title(sprintf('Phase-averaged vorticity, t/T = %.2f  (n = %d)', (k-1)/nb24, n24(b)));
  drawnow; fr = getframe(f); [im,map] = rgb2ind(fr.cdata,256,'nodither');
  if k == 1, imwrite(im,map,gif,'gif','LoopCount',inf,'DelayTime',0.15);
  else, imwrite(im,map,gif,'gif','WriteMode','append','DelayTime',0.15); end
end
close(f);
fprintf('bin counts 8: %s\nbin counts 24: %s\n', mat2str(n8'), mat2str(n24'));
disp('C2 done');

function [W, Uq, Vq, n, L2] = phase_avg(u, v, phi, use, nb, thr, mc, hx, hy)
  edges = linspace(-pi, pi, nb+1); bin = discretize(phi, edges);
  sz = size(u); W = nan([sz(1:2) nb]); Uq = W; Vq = W; L2 = W; n = zeros(nb,1);
  for b = 1:nb
    sel = bin == b & use; n(b) = nnz(sel);
    us = u(:,:,sel); vs = v(:,:,sel);
    okb = mean(~isnan(us),3) >= thr & ~mc;
    Ub = mean(us,3,'omitnan'); Vb = mean(vs,3,'omitnan'); Ub(~okb) = NaN; Vb(~okb) = NaN;
    [ux,uy] = gradient(Ub,hx,hy); [vx,vy] = gradient(Vb,hx,hy);
    W(:,:,b) = vx - uy; Uq(:,:,b) = Ub; Vq(:,:,b) = Vb;
    % lambda2 (2-D): eigenvalue of S^2+O^2 -> lambda2 = ux^2 + uy*vx  (incompressible in-plane approx.)
    L2(:,:,b) = ux.^2 + uy.*vx;
  end
end

function t = lam_thr(L)
  t = 0.15*max(-L(:),[],'omitnan');   % vortex-core threshold: 15 % of the most negative lambda2
end
