% B3  Figures of Part B (data evaluation, mean field, Reynolds stresses, TKE)
%     Member B, report chapters 3-4.
%   F01 raw image + valid fraction, F02 mean |U| + streamlines, F03 mean U and V, F04 mean vorticity,
%   F05 Reynolds stresses + in-plane TKE, F07 centreline, F08 profiles,
%   F09 four raw instantaneous fields (no gap filling), F14 convergence + PDFs (peak locking).
%   Normalisation as the worksheet asks: lengths / D, velocities / u_b (bulk velocity from A2),
%   Reynolds stresses and TKE / u_b^2. U0 = 1.183 u_b is printed for reference.
%   F06 (production, skewness) and V01 (threshold 0.5 vs 0.4) are in archive/B/B3x_extra_figures.m.
% Reads   B/B_stats.mat, B/B_mean.mat, B/B_velocity.mat, A/A_inflow.mat (U0, u_b, nd2)
% Writes  B/F01...F05, F07...F09, F14 (.png)
clear; close all;
addpath(fullfile(fileparts(mfilename('fullpath')),'..','common'));
c = piv_cfg(); fig = c.B; root = c.data;
S = load([c.B 'B_stats.mat']); A = load([c.B 'B_mean.mat']);
I = load([c.A 'A_inflow.mat'],'U0','ub','nd2');
load([c.B 'B_velocity.mat'],'u','v'); nt = size(u,3);
Uref = I.ub; D = S.D;                 % worksheet: velocities / u_b, stresses / u_b^2, lengths / D
fprintf('normalisation: U0 = %.4f m/s; u_b = %.4f m/s; U0/u_b = %.3f\n', I.U0, I.ub, I.U0/I.ub);
% four raw instantaneous fields, evenly spaced through the record (no selection, no gap filling)
snaps = round(linspace(1, nt, 5)); snaps = snaps(1:4);
snap_u = u(:,:,snaps); snap_v = v(:,:,snaps);
% ---- flip to Y increasing (meshgrid form) ----
fl = @(F) flipud(F);
X = fl(S.X); Y = fl(S.Y);
U = fl(S.U)/Uref; V = fl(S.V)/Uref; uu = fl(S.uu)/Uref^2; vv = fl(S.vv)/Uref^2; uv = fl(S.uv)/Uref^2;
W = fl(S.Wz)*D/Uref; k2 = fl(S.k2)/Uref^2; vf = fl(S.vf);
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
pcolor(X,Y,Um); shading interp; colormap(seq); caxis([0 2]); cb = colorbar; cb.Label.String = '|\langle U \rangle| / u_b';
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
nexttile; set(gca,'Color',nodata); hold on; pcolor(X,Y,U); shading interp; colormap(gca,div); caxis([-2 2]); cb=colorbar; cb.Label.String='\langle u \rangle / u_b';
contour(X,Y,U,[0 0],'k-','LineWidth',1.2); contour(X,Y,U,[0.5 1 1.5],':','Color',ink2,'LineWidth',0.8);
cyl(); axis image; xlim(xl); ylim(yl); xlabel('x/D'); ylabel('y/D'); title('Streamwise mean velocity (black: \langle u \rangle = 0)');
nexttile; set(gca,'Color',nodata); hold on; pcolor(X,Y,V); shading interp; colormap(gca,div); caxis([-0.6 0.6]); cb=colorbar; cb.Label.String='\langle v \rangle / u_b';
contour(X,Y,U,[0 0],'k-','LineWidth',1.2); cyl(); axis image; xlim(xl); ylim(yl); xlabel('x/D'); title('Transverse mean velocity');
exportgraphics(f,[fig 'F03_mean_U_V.png'],'Resolution',140); close(f);

%% F04: mean vorticity + vectors
f = figure('Position',[0 0 1100 760]); ax=axes; set(ax,'Color',nodata); hold on
Wm = W; Wm(~ok)=NaN; pcolor(X,Y,Wm); shading interp; colormap(div); caxis([-7 7]); cb=colorbar; cb.Label.String='\langle\omega_z\rangle D / u_b';
s = 3; quiver(X(1:s:end,1:s:end),Y(1:s:end,1:s:end),U(1:s:end,1:s:end),V(1:s:end,1:s:end),1.3,'Color',[ink 0.8],'LineWidth',0.6);
cyl(); axis image; xlim(xl); ylim(yl); xlabel('x/D'); ylabel('y/D');
title('Mean out-of-plane vorticity with mean velocity vectors (red: CCW, blue: CW)');
exportgraphics(f,[fig 'F04_mean_vorticity.png'],'Resolution',140); close(f);

%% F05: Reynolds stresses and TKE
f = figure('Position',[0 0 1500 1050]); tiledlayout(2,2,'TileSpacing','compact','Padding','compact');
% TKE: only the measured in-plane part k_2D = 1/2(u'^2+v'^2); w' is not measured by planar PIV.
flds = {uu, vv, uv, k2}; cls = {[0 0.55],[0 0.85],[-0.2 0.2],[0 0.55]}; cms = {seq,seq,div,seq};
lbl = {'\langle u''u''\rangle / u_b^2','\langle v''v''\rangle / u_b^2','\langle u''v''\rangle / u_b^2','k_{2D} / u_b^2,  k_{2D} = 1/2(\langle u''^2\rangle+\langle v''^2\rangle)'};
ttl = {'Streamwise normal stress','Transverse normal stress','Reynolds shear stress','Turbulent kinetic energy, measured in-plane part'};
for q=1:4
  nexttile; set(gca,'Color',nodata); hold on; F = flds{q}; F(~ok)=NaN; pcolor(X,Y,F); shading interp; colormap(gca,cms{q}); caxis(cls{q});
  cb=colorbar; cb.Label.String=lbl{q}; contour(X,Y,U,[0 0],'-','Color',ink2,'LineWidth',0.9); cyl(); axis image; xlim(xl); ylim(yl);
  xlabel('x/D'); ylabel('y/D'); title(ttl{q});
end
exportgraphics(f,[fig 'F05_reynolds_stresses.png'],'Resolution',140); close(f);

%% F07: centreline
xv = S.X(1,:); f = figure('Position',[0 0 1100 520]); hold on
dn = xv>0.5;
yline(0,'-','Color',[0.8 0.8 0.78],'LineWidth',1,'HandleVisibility','off');
p1=plot(xv(dn),A.Ucl(dn)/Uref,'-','Color',C{1}); p2=plot(xv(dn),A.urmscl(dn)/Uref,'-','Color',C{2}); p3=plot(xv(dn),A.vrmscl(dn)/Uref,'-','Color',C{3});
p4=plot(xv(dn),A.Vcl(dn)/Uref,'-','Color',C{4});
xline(Lr_c,'--','Color',ink2,'LineWidth',1,'HandleVisibility','off');
yl_ = ylim; text(Lr_c+0.03,yl_(2)-0.08*diff(yl_),sprintf('L_r = %.2f D (from rear)',Lr_rear),'Color',ink2);
xlabel('x/D  (y/D = 0)'); ylabel('velocity / u_b'); xlim([0.5 xl(2)]);
legend([p1 p2 p3 p4],{'\langle u\rangle','u_{rms}','v_{rms}','\langle v\rangle'},'Location','northwest','Box','off');
title('Wake centreline: mean velocity and fluctuation intensity'); grid on; set(gca,'GridColor',[0.85 0.85 0.83],'GridAlpha',1);
exportgraphics(f,[fig 'F07_centreline.png'],'Resolution',140); close(f);

%% F08: profiles at stations
stx = [0 0.75 1.0 1.5 2.0 2.5]; f = figure('Position',[0 0 1500 560]); tiledlayout(1,4,'TileSpacing','compact','Padding','compact');
qq = {S.U/Uref, sqrt(S.uu)/Uref, sqrt(S.vv)/Uref, S.uv/Uref^2}; qn = {'\langle u\rangle / u_b','u_{rms} / u_b','v_{rms} / u_b','\langle u''v''\rangle / u_b^2'};
yv = S.Y(:,1); hp = gobjects(numel(stx),1);
for q=1:4
  nexttile; hold on; grid on; set(gca,'GridColor',[0.88 0.88 0.86],'GridAlpha',1);
  for i=1:numel(stx), [~,ix]=min(abs(xv-stx(i))); hp(i)=plot(qq{q}(:,ix),yv,'-','Color',C{i},'LineWidth',1.8); end
  yline(0.5,':','Color',ink2,'LineWidth',0.8); yline(-0.5,':','Color',ink2,'LineWidth',0.8);
  xlabel(qn{q}); if q==1, ylabel('y/D'); end; ylim(yl);
end
lg = legend(hp, arrayfun(@(s) sprintf('x/D = %.2f',xv(find(abs(xv-s)==min(abs(xv-s)),1))),stx,'UniformOutput',false), 'Box','off'); lg.Layout.Tile='east';
exportgraphics(f,[fig 'F08_profiles.png'],'Resolution',140); close(f);

%% F09: instantaneous snapshots (raw vectors; gaps stay empty)
f = figure('Position',[0 0 1500 1050]); tiledlayout(2,2,'TileSpacing','compact','Padding','compact');
for q=1:4
  us = fl(snap_u(:,:,q))/Uref; vs = fl(snap_v(:,:,q))/Uref; us(~ok)=NaN; vs(~ok)=NaN;
  [dvx,~] = gradient(vs, X(1,2)-X(1,1), Y(2,1)-Y(1,1)); [~,duy] = gradient(us, X(1,2)-X(1,1), Y(2,1)-Y(1,1));
  w = dvx-duy;                                   % NaN wherever a neighbour vector is missing
  nexttile; set(gca,'Color',nodata); hold on; pcolor(X,Y,w); shading flat; colormap(gca,div); caxis([-14 14]);
  cb=colorbar; cb.Label.String='\omega_z D / u_b'; s=2;
  quiver(X(1:s:end,1:s:end),Y(1:s:end,1:s:end),us(1:s:end,1:s:end),vs(1:s:end,1:s:end),1.2,'Color',[ink 0.75],'LineWidth',0.5);
  cyl(); axis image; xlim(xl); ylim(yl); xlabel('x/D'); ylabel('y/D');
  title(sprintf('Instantaneous field #%d of %d (raw vectors, gray = no valid vector)', snaps(q), nt),'FontSize',9);
end
exportgraphics(f,[fig 'F09_instantaneous.png'],'Resolution',140); close(f);

%% F14: PDFs and convergence
cv = A.conv; f = figure('Position',[0 0 1500 500]); tiledlayout(1,3,'TileSpacing','compact','Padding','compact');
nexttile; hold on; n = (1:numel(cv.mean))';
plot(n,cv.mean/Uref,'-','Color',C{1}); plot(n,cv.rms/Uref,'-','Color',C{2});
xlabel('number of samples'); ylabel('running statistic / u_b'); legend({'mean u','u_{rms}'},'Box','off','Location','east');
title(sprintf('Convergence at (x/D, y/D) = (%.2f, %.2f)',cv.pt)); grid on; set(gca,'GridColor',[0.88 0.88 0.86],'GridAlpha',1);
nexttile; hold on; histogram(cv.pdf_u/Uref,60,'Normalization','pdf','FaceColor',C{1},'EdgeColor','w','FaceAlpha',0.85);
histogram(cv.pdf_v/Uref,60,'Normalization','pdf','FaceColor',C{2},'EdgeColor','w','FaceAlpha',0.6);
xlabel('velocity / u_b'); ylabel('PDF'); legend({'u','v'},'Box','off'); title(sprintf('PDF in the shear layer (%.2f, %.2f)',cv.pt));
nexttile; hold on; g1 = cv.pdf_u_cl(~isnan(cv.pdf_u_cl)); g2 = cv.pdf_v_cl(~isnan(cv.pdf_v_cl));
histogram(g1/Uref,60,'Normalization','pdf','FaceColor',C{1},'EdgeColor','w','FaceAlpha',0.85);
histogram(g2/Uref,60,'Normalization','pdf','FaceColor',C{2},'EdgeColor','w','FaceAlpha',0.6);
xlabel('velocity / u_b'); legend({'u','v'},'Box','off'); title(sprintf('PDF on the centreline (%.2f, %.2f)',cv.pt_cl));
exportgraphics(f,[fig 'F14_pdf_convergence.png'],'Resolution',140); close(f);

disp('B3 figures done');
