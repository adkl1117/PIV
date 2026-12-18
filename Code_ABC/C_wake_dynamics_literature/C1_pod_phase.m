% C1  Snapshot POD and phase averaging on the POD phase
%     Member C, report chapter 4 (unsteady wake).
%   POD of the velocity fluctuations by SVD; missing vectors filled by regionfill.
%   Phase phi = atan2(a2/sqrt(2 lam2), a1/sqrt(2 lam1)); fields with amplitude A > 0.5 enter a
%   12-bin phase average. The sign of phi is arbitrary: the vortex cores move upstream as phi
%   increases (A4), so physical time runs with decreasing phi.
% Reads   B/B_stats.mat, B/B_velocity.mat
% Writes  C/C_pod.mat (modes, energies, coefficients a, phi, amp, phase averages)
%         <- hand-off: phi/amp/a to A (sampling rate) and B (snapshots in F09)
clear; close all;
addpath(fullfile(fileparts(mfilename('fullpath')),'..','common'));
c = piv_cfg(); out = c.C;
S = load([c.B 'B_stats.mat']); load([c.B 'B_velocity.mat'],'u','v');
X = S.X; ok = S.stat_ok;

%% POD (snapshot via SVD)
nt = size(u,3);
pod_pts = S.stat_ok; pod_pts(:,[1 2 end]) = false; np_ = nnz(pod_pts);
% gappy data: fill missing fluctuations by spatial (Laplace) interpolation inside the domain
Uref = S.U; Vref = S.V; A = zeros(2*np_, nt);
for k = 1:nt
  fu = u(:,:,k)-Uref; fv = v(:,:,k)-Vref; fu(~pod_pts)=0; fv(~pod_pts)=0;
  hu = isnan(fu) & pod_pts; hv = isnan(fv) & pod_pts;
  fu(isnan(fu))=0; fv(isnan(fv))=0;
  if any(hu(:)), fu = regionfill(fu,hu); end
  if any(hv(:)), fv = regionfill(fv,hv); end
  A(:,k) = [fu(pod_pts); fv(pod_pts)];
end
gapfrac = 1-mean(mean(~isnan(u(repmat(pod_pts,1,1,nt)))));
fprintf('POD domain gap fraction (interpolated): %.1f%%\n', 100*gapfrac);
[Phi,Sig,Vt] = svd(A,'econ'); clear A
lam = diag(Sig).^2/nt; en_all = lam/sum(lam); a = Vt*Sig; clear Vt
fprintf('POD: %d points, energy modes 1-6: %s %%, cum 10: %.3f\n', np_, mat2str(round(100*en_all(1:6)',2)), sum(en_all(1:10)));
nm = 10; modes = nan([size(X) 2 nm]);
for k=1:nm
  t = nan(size(X)); t(pod_pts) = Phi(1:np_,k); modes(:,:,1,k)=t;
  t = nan(size(X)); t(pod_pts) = Phi(np_+1:end,k); modes(:,:,2,k)=t;
end
a = a(:,1:50); lam50 = lam(1:50); clear Phi Sig

%% phase from modes 1,2 and 12-bin phase average
phi = atan2(a(:,2)/sqrt(2*lam(2)), a(:,1)/sqrt(2*lam(1)));
amp = sqrt(a(:,1).^2/(2*lam(1)) + a(:,2).^2/(2*lam(2)));
nbin = 12; edges = linspace(-pi,pi,nbin+1); bin = discretize(phi,edges);
use = amp > 0.5;
Uph = nan([size(X) nbin]); Vph = Uph; Wph = Uph; nph = zeros(nbin,1);
hx = S.hx; hy = S.hy; sy = S.sy;
for b=1:nbin
  sel = bin==b & use; nph(b)=nnz(sel);
  Ub_ = mean(u(:,:,sel),3,'omitnan'); Vb_ = mean(v(:,:,sel),3,'omitnan'); Ub_(~ok)=NaN; Vb_(~ok)=NaN;
  Uph(:,:,b)=Ub_; Vph(:,:,b)=Vb_;
  [dvx,~] = gradient(Vb_,hx,hy*sy); [~,duy] = gradient(Ub_,hx,hy*sy); Wph(:,:,b) = dvx-duy;
end
fprintf('phase bin counts: %s (used %d of %d)\n', mat2str(nph'), nnz(use), nt);
save([out 'C_pod.mat'],'modes','en_all','lam50','a','phi','amp','use','nbin','Uph','Vph','Wph','nph','pod_pts','-v7.3');
disp('C1 saved');
