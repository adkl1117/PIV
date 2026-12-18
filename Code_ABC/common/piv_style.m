function st = piv_style(variant)
% Shared figure style: colours, colour maps, cylinder patch and graphics defaults.
%   st = piv_style()       field and line figures (F.., V..)
%   st = piv_style('lit')  adds the legend defaults of the literature figures (L.., N..)
if nargin < 1, variant = 'base'; end
hex = @(h) sscanf(h(2:end),'%2x%2x%2x',[1 3])/255;
st.hex = hex;
st.C = cellfun(hex,{'#2a78d6','#eb6834','#1baf7a','#eda100','#e87ba4','#008300','#6250d6','#e34948'},'UniformOutput',false);
st.ink = hex('#0b0b0b'); st.ink2 = hex('#52514e'); st.mut = hex('#8a8984');
st.nodata = hex('#cfcdc6'); st.cylc = hex('#3a3936'); st.grid_c = [0.88 0.88 0.86];
seqk = {'#f4f8fd','#cde2fb','#9ec5f4','#6da7ec','#3987e5','#256abf','#184f95','#0d366b'};
st.seq = interp1(linspace(0,1,numel(seqk)), cell2mat(cellfun(hex,seqk','UniformOutput',false)), linspace(0,1,256));
divk = {'#0d366b','#256abf','#6da7ec','#cde2fb','#f0efec','#f8d0cf','#ee8a89','#d23c3b','#8a1f1f'};
st.div = interp1(linspace(0,1,numel(divk)), cell2mat(cellfun(hex,divk','UniformOutput',false)), linspace(0,1,256));
set(groot,'defaultAxesFontSize',10,'defaultTextColor',st.ink,'defaultAxesXColor',st.ink2,'defaultAxesYColor',st.ink2, ...
    'defaultAxesTickDir','out','defaultAxesBox','off','defaultFigureColor','w','defaultAxesLineWidth',0.8, ...
    'defaultLineLineWidth',2,'defaultAxesTitleFontWeight','normal','defaultAxesTitleFontSizeMultiplier',1.1);
if strcmp(variant,'lit')
  set(groot,'defaultAxesTitleFontSizeMultiplier',1.05,'defaultLegendBox','off','defaultLegendFontSize',9);
end
st.th = linspace(0,2*pi,200);
th = st.th; cylc = st.cylc;
st.cyl = @() fill(0.5*cos(th),0.5*sin(th),cylc,'EdgeColor','none');
end
