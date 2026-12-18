% B3  Figures of the processing and of the time-averaged field
%     Member B, report chapters 3-4 (worksheet: vector, contour and line plots of the mean field,
%     Reynolds stresses (rms) and TKE).
%   F01 raw image + valid fraction, F02 mean |U| + streamlines, F03 mean U and V, F04 mean vorticity,
%   F05 Reynolds stresses + TKE, F06 production + skewness, F07 centreline, F08 profiles,
%   F09 instantaneous snapshots, F14 convergence + PDFs (peak locking),
%   V01 statistics threshold vf >= 0.5 vs 0.4.
%   NOTE: velocities are normalised with U0 (approach velocity at cylinder height, A2). The worksheet
%   asks for u_b: multiply velocities by U0/u_b (about 1.18) and stresses by (U0/u_b)^2 (about 1.40),
%   or change "Uref" below to I.ub; then also change the colour limits and every axis/colour-bar label
%   that says U_0 (search for "U_0" in this file).
% Reads   B/B_stats.mat, B/B_mean.mat, B/B_velocity.mat, A/A_inflow.mat (U0, nd), C/C_pod.mat (phase)
% Writes  B/F01...F09, F14, V01 (.png), B/B_snapshots.mat
clear; close all;
addpath(fullfile(fileparts(mfilename('fullpath')),'..','common'));
c = piv_cfg(); fig = c.B; root = c.data;
S = load([c.B 'B_stats.mat']); A = load([c.B 'B_mean.mat']);
I = load([c.A 'A_inflow.mat'],'U0','ub','nd2'); P = load([c.C 'C_pod.mat'],'phi','amp');
load([c.B 'B_velocity.mat'],'u','v'); nt = size(u,3);
Uref = I.U0; U0 = Uref; D = S.D;
fprintf('normalisation: U0 = %.4f m/s; u_b = %.4f m/s; U0/u_b = %.3f\n', I.U0, I.ub, I.U0/I.ub);
% four instantaneous fields at four shedding phases (strongest 400 shedding samples)
[~,ordA] = sort(P.amp,'descend'); cand = ordA(1:400); snaps = zeros(4,1);
for q=1:4, target = -pi + (q-1)*pi/2; [~,j] = min(abs(angle(exp(1i*(P.phi(cand)-target))))); snaps(q) = cand(j); end
snap_u = u(:,:,snaps); snap_v = v(:,:,snaps);
save([c.B 'B_snapshots.mat'],'snaps','snap_u','snap_v');
% ---- flip to Y increasing (meshgrid form) ----
fl = @(F) flipud(F);
X = fl(S.X); Y = fl(S.Y);
U = fl(S.U)/U0; V = fl(S.V)/U0; uu = fl(S.uu)/U0^2; vv = fl(S.vv)/U0^2; uv = fl(S.uv)/U0^2;
W = fl(S.Wz)*D/U0; k2 = fl(S.k2)/U0^2; Pr = fl(S.Prod)*D/U0^3; Su = fl(S.Su); Sv = fl(S.Sv); vf = fl(S.vf);
ok = fl(S.stat_ok);
xl = [min(X(:)) max(X(:))]; yl = [min(Y(:)) max(Y(:))];
st = piv_style(); C = st.C; ink = st.ink; ink2 = st.ink2; nodata = st.nodata; seq = st.seq; div = st.div; th = st.th; cyl = st.cyl;
Lr_c = A.Lr; Lr_rear = A.Lr - 0.5;   % B2: L_r from the cylinder centre; the report quotes it from the rear surface

%% F01: raw image + valid fraction
Iraw = double(imread([root 'Samples/cyl_000000.T000.D000.P000.H000.LA.TIF']));
f = figure('Position',[0 0 1500 560]);
tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
nexttile; mag = S.mag; xc = c.xc_px; yr = c.yc_row;
xi = ((1:1392)-xc)*mag/D; yi = ((1040-(1:1040))-(1040-yr))*mag/D;
imagesc(xi,yi,Iraw); set(gca,'YDir','normal'); colormap(gca,gray); caxis(prctile(Iraw(:),[1 99.6])); axis image; hold on
plot(0.5*cos(th),0.5*sin(th),'Color',C{2},'LineWidth',1.2);
plot(X(1:4:end,1:4:end),Y(1:4:end,1:4:end),'.','Color',C{1},'MarkerSize',4);
xlabel('x/D'); ylabel('y/D'); title('Raw particle image (frame A, #0) with every 4th vector position');
nexttile; pcolor(X,Y,100*vf); shading flat; axis image; hold on; cyl(); colormap(gca,seq); cb=colorbar; cb.Label.String='valid vectors [%]';
caxis([0 100]); xlabel('x/D'); ylabel('y/D'); title(sprintf('Valid-vector fraction after filtering (mean %.1f %%)', 100*mean(vf(:))));
contour(X,Y,vf,[0.5 0.5],'Color',C{2},'LineWidth',1.2);
text(-0.1,-0.85,'laser shadow','Color',ink,'FontSize',9,'HorizontalAlignment','center');
exportgraphics(f,[fig 'F01_raw_valid.png'],'Resolution',140); close(f);

%% F02: mean velocity magnitude + streamlines
Um = hypot(U,V); Um(~ok) = NaN;
f = figure('Position',[0 0 1100 760]); ax = axes; set(ax,'Color',nodata); hold on
pcolor(X,Y,Um); shading interp; colormap(seq); caxis([0 1.7]); cb = colorbar; cb.Label.String = '|\langle U \rangle| / U_0';
U2 = U; V2 = V; U2(isnan(U2))=0; V2(isnan(V2))=0;
hs = streamslice(X,Y,U2,V2,2.2); set(hs,'Color',[ink 0.75],'LineWidth',0.7);
contour(X,Y,U,[0 0],'--','Color',C{2},'LineWidth',1.6);
cyl(); axis image; xlim(xl); ylim(yl); xlabel('x/D'); ylabel('y/D');
title(sprintf('Time-averaged velocity magnitude and streamlines (N = %d, Re_D = u_b D/\\nu \\approx %.0f)', nt, I.nd2.ReD));
text(Lr_c,0.08,sprintf(' L_r = %.2f D (from rear)',Lr_rear),'Color',C{2},'FontSize',10,'FontWeight','bold');
plot(Lr_c,0,'o','MarkerFaceColor',C{2},'MarkerEdgeColor','w','MarkerSize',8);
text(xl(1)+0.05,yl(1)+0.07,'gray = no valid data (cylinder, laser shadow)','Color',ink2,'FontSize',8.5);
exportgraphics(f,[fig 'F02_mean_streamlines.png'],'Resolution',140); close(f);

%% F03: mean U, V
f = figure('Position',[0 0 1500 560]); tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
nexttile; set(gca,'Color',nodata); hold on; pcolor(X,Y,U); shading interp; colormap(gca,div); caxis([-1.7 1.7]); cb=colorbar; cb.Label.String='\langle u \rangle / U_0';
contour(X,Y,U,[0 0],'k-','LineWidth',1.2); contour(X,Y,U,[0.5 1 1.5],':','Color',ink2,'LineWidth',0.8);
cyl(); axis image; xlim(xl); ylim(yl); xlabel('x/D'); ylabel('y/D'); title('Streamwise mean velocity (black: \langle u \rangle = 0)');
nexttile; set(gca,'Color',nodata); hold on; pcolor(X,Y,V); shading interp; colormap(gca,div); caxis([-0.5 0.5]); cb=colorbar; cb.Label.String='\langle v \rangle / U_0';
contour(X,Y,U,[0 0],'k-','LineWidth',1.2); cyl(); axis image; xlim(xl); ylim(yl); xlabel('x/D'); title('Transverse mean velocity');
exportgraphics(f,[fig 'F03_mean_U_V.png'],'Resolution',140); close(f);

%% F04: mean vorticity + vectors
f = figure('Position',[0 0 1100 760]); ax=axes; set(ax,'Color',nodata); hold on
Wm = W; Wm(~ok)=NaN; pcolor(X,Y,Wm); shading interp; colormap(div); caxis([-6 6]); cb=colorbar; cb.Label.String='\langle\omega_z\rangle D / U_0';
s = 3; quiver(X(1:s:end,1:s:end),Y(1:s:end,1:s:end),U(1:s:end,1:s:end),V(1:s:end,1:s:end),1.3,'Color',[ink 0.8],'LineWidth',0.6);
cyl(); axis image; xlim(xl); ylim(yl); xlabel('x/D'); ylabel('y/D');
title('Mean out-of-plane vorticity with mean velocity vectors (red: CCW, blue: CW)');
exportgraphics(f,[fig 'F04_mean_vorticity.png'],'Resolution',140); close(f);

%% F05: Reynolds stresses and TKE
f = figure('Position',[0 0 1500 1050]); tiledlayout(2,2,'TileSpacing','compact','Padding','compact');
% TKE: the measured in-plane part k_2D = 1/2(u'^2+v'^2). A 3D estimate (w'^2 = (u'^2+v'^2)/2, i.e.
% k_3D = 3/2 k_2D) is in B_stats.k3; quote it only with that assumption.
flds = {uu, vv, uv, k2}; cls = {[0 0.4],[0 0.6],[-0.15 0.15],[0 0.4]}; cms = {seq,seq,div,seq};
lbl = {'\langle u''u''\rangle / U_0^2','\langle v''v''\rangle / U_0^2','\langle u''v''\rangle / U_0^2','k_{2D} / U_0^2,  k_{2D} = 1/2(\langle u''^2\rangle+\langle v''^2\rangle)'};
ttl = {'Streamwise normal stress','Transverse normal stress','Reynolds shear stress','Turbulent kinetic energy, measured in-plane part'};
for q=1:4
  nexttile; set(gca,'Color',nodata); hold on; F = flds{q}; F(~ok)=NaN; pcolor(X,Y,F); shading interp; colormap(gca,cms{q}); caxis(cls{q});
  cb=colorbar; cb.Label.String=lbl{q}; contour(X,Y,U,[0 0],'-','Color',ink2,'LineWidth',0.9); cyl(); axis image; xlim(xl); ylim(yl);
  xlabel('x/D'); ylabel('y/D'); title(ttl{q});
end
exportgraphics(f,[fig 'F05_reynolds_stresses.png'],'Resolution',140); close(f);

%% F06: production + skewness
f = figure('Position',[0 0 1500 520]); tiledlayout(1,3,'TileSpacing','compact','Padding','compact');
nexttile; set(gca,'Color',nodata); hold on; F=Pr; F(~ok)=NaN; pcolor(X,Y,F); shading interp; colormap(gca,div); caxis([-1.2 1.2]);
cb=colorbar; cb.Label.String='P_k D / U_0^3'; cyl(); axis image; xlim(xl); ylim(yl); xlabel('x/D'); ylabel('y/D'); title('TKE production (in-plane terms)');
nexttile; set(gca,'Color',nodata); hold on; F=Su; F(~ok)=NaN; pcolor(X,Y,F); shading interp; colormap(gca,div); caxis([-1.5 1.5]);
cb=colorbar; cb.Label.String='S_u'; cyl(); axis image; xlim(xl); ylim(yl); xlabel('x/D'); title('Skewness of u''');
nexttile; set(gca,'Color',nodata); hold on; F=Sv; F(~ok)=NaN; pcolor(X,Y,F); shading interp; colormap(gca,div); caxis([-1.5 1.5]);
cb=colorbar; cb.Label.String='S_v'; cyl(); axis image; xlim(xl); ylim(yl); xlabel('x/D'); title('Skewness of v''');
exportgraphics(f,[fig 'F06_production_skewness.png'],'Resolution',140); close(f);

%% F07: centreline
xv = S.X(1,:); f = figure('Position',[0 0 1100 520]); hold on
dn = xv>0.5;
yline(0,'-','Color',[0.8 0.8 0.78],'LineWidth',1,'HandleVisibility','off');
p1=plot(xv(dn),A.Ucl(dn)/U0,'-','Color',C{1}); p2=plot(xv(dn),A.urmscl(dn)/U0,'-','Color',C{2}); p3=plot(xv(dn),A.vrmscl(dn)/U0,'-','Color',C{3});
p4=plot(xv(dn),A.Vcl(dn)/U0,'-','Color',C{4});
xline(Lr_c,'--','Color',ink2,'LineWidth',1,'HandleVisibility','off');
text(Lr_c+0.03,1.15,sprintf('L_r = %.2f D (from rear)',Lr_rear),'Color',ink2);
xlabel('x/D  (y/D = 0)'); ylabel('velocity / U_0'); xlim([0.5 xl(2)]);
legend([p1 p2 p3 p4],{'\langle u\rangle','u_{rms}','v_{rms}','\langle v\rangle'},'Location','northwest','Box','off');
title('Wake centreline: mean velocity and fluctuation intensity'); grid on; set(gca,'GridColor',[0.85 0.85 0.83],'GridAlpha',1);
exportgraphics(f,[fig 'F07_centreline.png'],'Resolution',140); close(f);

%% F08: profiles at stations
stx = [0 0.75 1.0 1.5 2.0 2.5]; f = figure('Position',[0 0 1500 560]); tiledlayout(1,4,'TileSpacing','compact','Padding','compact');
qq = {S.U/U0, sqrt(S.uu)/U0, sqrt(S.vv)/U0, S.uv/U0^2}; qn = {'\langle u\rangle / U_0','u_{rms} / U_0','v_{rms} / U_0','\langle u''v''\rangle / U_0^2'};
yv = S.Y(:,1); hp = gobjects(numel(stx),1);
for q=1:4
  nexttile; hold on; grid on; set(gca,'GridColor',[0.88 0.88 0.86],'GridAlpha',1);
  for i=1:numel(stx), [~,ix]=min(abs(xv-stx(i))); hp(i)=plot(qq{q}(:,ix),yv,'-','Color',C{i},'LineWidth',1.8); end
  yline(0.5,':','Color',ink2,'LineWidth',0.8); yline(-0.5,':','Color',ink2,'LineWidth',0.8);
  xlabel(qn{q}); if q==1, ylabel('y/D'); end; ylim(yl);
end
lg = legend(hp, arrayfun(@(s) sprintf('x/D = %.2f',xv(find(abs(xv-s)==min(abs(xv-s)),1))),stx,'UniformOutput',false), 'Box','off'); lg.Layout.Tile='east';
exportgraphics(f,[fig 'F08_profiles.png'],'Resolution',140); close(f);

%% F09: instantaneous snapshots
f = figure('Position',[0 0 1500 1050]); tiledlayout(2,2,'TileSpacing','compact','Padding','compact');
for q=1:4
  us = fl(snap_u(:,:,q))/U0; vs = fl(snap_v(:,:,q))/U0; holes = isnan(us);
  m = ok; uf = us; vfl = vs; uf(~m)=0; vfl(~m)=0;
  uf = regionfill(uf, holes & m); vfl = regionfill(vfl, holes & m);
  uf(~m)=NaN; vfl(~m)=NaN;
  [dvx,~] = gradient(vfl, X(1,2)-X(1,1), Y(2,1)-Y(1,1)); [~,duy] = gradient(uf, X(1,2)-X(1,1), Y(2,1)-Y(1,1));
  w = dvx-duy; w(~m)=NaN;
  nexttile; set(gca,'Color',nodata); hold on; pcolor(X,Y,w); shading interp; colormap(gca,div); caxis([-12 12]);
  cb=colorbar; cb.Label.String='\omega_z D / U_0'; s=2;
  quiver(X(1:s:end,1:s:end),Y(1:s:end,1:s:end),uf(1:s:end,1:s:end),vfl(1:s:end,1:s:end),1.2,'Color',[ink 0.75],'LineWidth',0.5);
  cyl(); axis image; xlim(xl); ylim(yl); xlabel('x/D'); ylabel('y/D');
  title(sprintf('Snapshot #%d  (POD phase %.0f°; one of the 400 strongest-shedding fields, gaps interpolated)', snaps(q), P.phi(snaps(q))*180/pi),'FontSize',9);
end
exportgraphics(f,[fig 'F09_instantaneous.png'],'Resolution',140); close(f);

%% F14: PDFs and convergence
cv = A.conv; f = figure('Position',[0 0 1500 500]); tiledlayout(1,3,'TileSpacing','compact','Padding','compact');
nexttile; hold on; n = (1:numel(cv.mean))';
plot(n,cv.mean/U0,'-','Color',C{1}); plot(n,cv.rms/U0,'-','Color',C{2});
xlabel('number of samples'); ylabel('running statistic / U_0'); legend({'mean u','u_{rms}'},'Box','off','Location','east');
title(sprintf('Convergence at (x/D, y/D) = (%.2f, %.2f)',cv.pt)); grid on; set(gca,'GridColor',[0.88 0.88 0.86],'GridAlpha',1);
nexttile; hold on; histogram(cv.pdf_u/U0,60,'Normalization','pdf','FaceColor',C{1},'EdgeColor','w','FaceAlpha',0.85);
histogram(cv.pdf_v/U0,60,'Normalization','pdf','FaceColor',C{2},'EdgeColor','w','FaceAlpha',0.6);
xlabel('velocity / U_0'); ylabel('PDF'); legend({'u','v'},'Box','off'); title(sprintf('PDF in the shear layer (%.2f, %.2f)',cv.pt));
nexttile; hold on; g1 = cv.pdf_u_cl(~isnan(cv.pdf_u_cl)); g2 = cv.pdf_v_cl(~isnan(cv.pdf_v_cl));
histogram(g1/U0,60,'Normalization','pdf','FaceColor',C{1},'EdgeColor','w','FaceAlpha',0.85);
histogram(g2/U0,60,'Normalization','pdf','FaceColor',C{2},'EdgeColor','w','FaceAlpha',0.6);
xlabel('velocity / U_0'); legend({'u','v'},'Box','off'); title(sprintf('PDF on the centreline (%.2f, %.2f)',cv.pt_cl));
exportgraphics(f,[fig 'F14_pdf_convergence.png'],'Resolution',140); close(f);

%% V01: statistics threshold vf >= 0.5 (used) vs vf >= 0.4 (relaxed), from s11
thr = 0.4; mc = fl(S.mask_cyl);
u = flip(u,1)/U0; v = flip(v,1)/U0;
ok5 = vf >= 0.5 & ~mc; ok4 = vf >= thr & ~mc; gained = ok4 & ~ok5;
fprintf('points kept: vf>=0.5 %d, vf>=%.1f %d (+%d)\n', nnz(ok5), thr, nnz(ok4), nnz(gained));
Umv = mean(u,3,'omitnan'); Vmv = mean(v,3,'omitnan'); clear u v
org = st.hex('#eb6834');
f = figure('Position',[0 0 1700 640]); tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
oks = {ok5, ok4}; ttl = {'vf \geq 0.5 (current report)', sprintf('vf \\geq %.1f (relaxed)', thr)};
for q = 1:2
  ax = nexttile; set(ax,'Color',nodata); hold on
  M = hypot(Umv,Vmv); M(~oks{q}) = NaN; pcolor(X,Y,M); shading interp; colormap(ax,seq); caxis([0 1.7]);
  U2 = Umv; V2 = Vmv; U2(~oks{q}|isnan(U2)) = 0; V2(~oks{q}|isnan(V2)) = 0;
  hs = streamslice(X,Y,U2,V2,2.2); set(hs,'Color',[ink 0.75],'LineWidth',0.6);
  Uz = Umv; Uz(~oks{q}) = NaN; contour(X,Y,Uz,[0 0],'--','Color',org,'LineWidth',1.4);
  if q == 2, contour(X,Y,double(gained),[0.5 0.5],'-','Color',[0.55 0.2 0.7],'LineWidth',1.1); end
  cyl(); axis image; xlim(xl); ylim(yl); xlabel('x/D'); ylabel('y/D');
  title(['Time-averaged |U|/U_0 and streamlines, ' ttl{q}]);
end
cb = colorbar; cb.Layout.Tile = 'east'; cb.Label.String = '|\langle U\rangle| / U_0';
text(xl(1)+0.1, yl(2)-0.07, sprintf('purple outline: %d grid points added by vf \\geq %.1f (rms there likely biased low)', nnz(gained), thr), ...
     'Color','w','FontSize',9.5,'FontWeight','bold');
exportgraphics(f,[fig 'V01_mean_vf04_vs_vf05.png'],'Resolution',130); close(f);
disp('B3 figures done');
