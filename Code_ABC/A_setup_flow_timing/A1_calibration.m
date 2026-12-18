% A1  Calibration: magnification from the cylinder diameter D = 32.15 mm
%     Member A, report chapter 3 "Measurement and calibration".
%   1. Mean of the 11 particle images: the cylinder is a particle-free disc. Its edge is
%      blurred, so this fit is only a cross-check.
%   2. Calibration image: circle fits to the illuminated cylinder rim (inner half-maximum,
%      peak, outer half-maximum). The ring-peak fit is the calibration used for all
%      velocities (piv_cfg: D = 376.9 px, centre 386.9 / 588.5 px -> 0.0853 mm/px).
% Reads   Samples/*.TIF, Calibration/*.TIF
% Writes  A/A_calibration.mat, A/fig00_calibration.png, A/F16_calibration.png
clear; close all;
addpath(fullfile(fileparts(mfilename('fullpath')),'..','common'));
c = piv_cfg(); root = c.data; out = c.A; D_mm = c.D_mm;
st = piv_style(); C = st.C; th = st.th;

%% 1. particle-free disc in the mean particle image (cross-check)
d = dir([root 'Samples/*.TIF']);
A = zeros(1040,1392);
for k=1:numel(d), A = A + double(imread([root 'Samples/' d(k).name])); end
A = A/numel(d);                                  % mean particle image (particles outside, none inside)
G = imgaussfilt(A,3);
c0 = [387 590];                                  % rough centre (x, row)
ang = (0:1:359)'*pi/180; r = (100:0.5:280)';
rim = nan(size(ang));
for i=1:numel(ang)
  xs = c0(1)+r*cos(ang(i)); ys = c0(2)-r*sin(ang(i));
  ok = xs>1 & xs<1392 & ys>1 & ys<1040; if ~all(ok), continue; end
  p = interp2(G,xs,ys);
  pin = median(p(r<150)); pout = median(p(r>230));
  if pout-pin < 3, continue; end
  j = find(p > (pin+pout)/2, 1, 'first');       % first crossing of mid-level going outward
  if ~isempty(j), rim(i) = r(j); end
end
ok = ~isnan(rim);
for it=1:4   % robust algebraic circle fit with outlier rejection
  X = c0(1)+rim(ok).*cos(ang(ok)); Y = c0(2)-rim(ok).*sin(ang(ok));
  M = [X Y ones(size(X))]; b = -(X.^2+Y.^2); p = M\b;
  xc = -p(1)/2; yc = -p(2)/2; R = sqrt(xc^2+yc^2-p(3));
  e = sqrt((X-xc).^2+(Y-yc).^2)-R; s = 1.4826*median(abs(e));
  idx = find(ok); ok(idx(abs(e)>2.5*s)) = false;
end
X = c0(1)+rim(ok).*cos(ang(ok)); Y = c0(2)-rim(ok).*sin(ang(ok));
e = sqrt((X-xc).^2+(Y-yc).^2)-R;
Dh = (max(X)-min(X)); Dv = (max(Y)-min(Y));      % horizontal / vertical extent (ellipse check)
mag = D_mm/(2*R);                                % mm per px
fprintf('Particle-free disc: xc=%.1f px, row=%.1f px, R=%.2f px, D=%.1f px, N=%d pts, rms=%.2f px\n', xc,yc,R,2*R,sum(ok),rms(e));
fprintf('Extent: Dh=%.1f px, Dv=%.1f px\n', Dh, Dv);
fprintf('Magnification (cross-check only) = %.5f mm/px  (%.2f px/mm)\n', mag, 1/mag);
fprintf('Uncertainty for +-3 px edge error: %.5f .. %.5f mm/px (+-%.1f%%)\n', D_mm/(2*R+3), D_mm/(2*R-3), 100*3/(2*R));
cal.mag_mm_per_px = mag; cal.xc_px = xc; cal.yc_row = yc; cal.R_px = R; cal.D_mm = D_mm; cal.rms = rms(e);
f = figure('Visible','off','Position',[0 0 1100 820]);
imagesc(G); colormap gray; axis image; hold on; caxis(prctile(G(:),[1 99.7]));
plot(X,Y,'c.','MarkerSize',6); t=linspace(0,2*pi,400); plot(xc+R*cos(t),yc+R*sin(t),'r-','LineWidth',1.2); plot(xc,yc,'r+','MarkerSize',14);
title(sprintf('Cylinder edge fit: D = %.1f px  \\rightarrow  %.4f mm/px', 2*R, mag));
exportgraphics(f,[out 'fig00_calibration.png'],'Resolution',130); close(f);

%% 2. illuminated rim on the calibration image (adopted calibration)
Craw = double(imread([root 'Calibration/Generated000000.T000.D000.P000.H000.LA.TIF']));
Cs = imgaussfilt(Craw,1.5);
c0=[388.5 594.5]; ang=(0:1:359)'*pi/180; r=(150:0.25:230)';
pk=nan(size(ang)); outer=nan(size(ang)); inner=nan(size(ang));
for i=1:numel(ang)
  xs=c0(1)+r*cos(ang(i)); ys=c0(2)-r*sin(ang(i)); if any(xs<1|xs>1392|ys<1|ys>1040), continue; end
  p=interp2(Cs,xs,ys); [m,j]=max(p); bg=median(p(r>215));
  if m-bg<40, continue; end
  pk(i)=r(j); hh=bg+(m-bg)/2;
  jo=find(p(j:end)<hh,1,'first'); if ~isempty(jo), outer(i)=r(j+jo-1); end
  ji=find(p(1:j)<hh,1,'last'); if ~isempty(ji), inner(i)=r(ji); end
end
names={'ring inner half-max','ring peak','ring outer half-max'}; V={inner,pk,outer};
ring = struct('name',names,'xc',NaN,'yc',NaN,'R',NaN,'N',NaN,'rms',NaN,'mag_mm_per_px',NaN);
for q=1:3
  rr=V{q}; ok=~isnan(rr);
  for it=1:5
    X=c0(1)+rr(ok).*cos(ang(ok)); Y=c0(2)-rr(ok).*sin(ang(ok));
    p=[X Y ones(size(X))]\(-(X.^2+Y.^2)); xc=-p(1)/2; yc=-p(2)/2; R=sqrt(xc^2+yc^2-p(3));
    e=hypot(X-xc,Y-yc)-R; s=1.4826*median(abs(e)); idx=find(ok); ok(idx(abs(e)>2.5*s))=false;
  end
  ring(q).xc=xc; ring(q).yc=yc; ring(q).R=R; ring(q).N=sum(ok); ring(q).rms=rms(e); ring(q).mag_mm_per_px=D_mm/(2*R);
  fprintf('%-20s: xc=%.1f row=%.1f D=%.1f px, N=%d, rms=%.2f -> %.5f mm/px\n',names{q},xc,yc,2*R,sum(ok),rms(e),D_mm/(2*R));
end
fprintf('Adopted in piv_cfg (ring peak, rounded): D = %.1f px, centre %.1f / %.1f px -> %.5f mm/px\n', c.Dpx, c.xc_px, c.yc_row, c.mag*1e3);
fprintf('Particle-free disc vs adopted magnification: %+.1f %%\n', 100*(cal.mag_mm_per_px/(c.mag*1e3)-1));
save([out 'A_calibration.mat'],'cal','ring');

%% F16: calibration image with the three rim definitions
f = figure('Position',[0 0 1500 600]); tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
xc = c.xc_px; yr = c.yc_row; Rr = [ring.R];
nexttile; imagesc(Craw); colormap(gca,gray); caxis(prctile(Craw(:),[1 99.7])); axis image; hold on
plot(xc+Rr(2)*cos(th),yr+Rr(2)*sin(th),'-','Color',C{2},'LineWidth',1.2); plot(xc,yr,'+','Color',C{2},'MarkerSize',14);
title('Calibration image: circle fit to the illuminated cylinder rim'); xlabel('x [px]'); ylabel('row [px]');
nexttile; imagesc(Craw); colormap(gca,gray); caxis(prctile(Craw(:),[1 99.9])); axis image; hold on; xlim([150 330]); ylim([420 760]);
plot(xc+Rr(1)*cos(th),yr+Rr(1)*sin(th),':','Color',C{1},'LineWidth',1.2);
plot(xc+Rr(2)*cos(th),yr+Rr(2)*sin(th),'-','Color',C{2},'LineWidth',1.2);
plot(xc+Rr(3)*cos(th),yr+Rr(3)*sin(th),':','Color',C{3},'LineWidth',1.2);
legend({sprintf('inner half-max D=%.0f px',2*Rr(1)),sprintf('rim peak D=%.1f px',2*Rr(2)),sprintf('outer half-max D=%.1f px',2*Rr(3))}, ...
  'Box','off','TextColor','w','Location','southeast');
title('Zoom: rim edge definitions (uncertainty band)');
exportgraphics(f,[out 'F16_calibration.png'],'Resolution',140); close(f);
disp('A1 done');
