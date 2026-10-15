function make_family_figure(recompute)
% MAKE_FAMILY_FIGURE  Draw the designed three-panel Paper 1 illustration.
%
% Run:
%   make_family_figure          % use companion data, or compute if absent
%   make_family_figure(true)    % recompute the model from its primitives
%
% Base MATLAB only; no toolbox. Tested by static review, not executed here.
% The companion family-figure-data.mat contains the same computed model data
% used for the supplied Python-rendered preview. This file can also run alone.
%
% Outputs beside this file:
%   family-fancy-matlab.pdf  (three-panel figure)
%   family-fancy-matlab.png  (300 dpi)
%   family-surface-3d-matlab.pdf / .png / .fig (large, rotatable surface)
%
% Layout and colors intentionally match family-designed-preview.png.
% Numerical illustration at eps=2e-8; the threshold in Appendix F remains
% nonexplicit, so this computation supplies no global-optimality certificate.

if nargin < 1, recompute = false; end
here = fileparts(mfilename('fullpath'));
dataFile = fullfile(here,'family-figure-data.mat');
if ~recompute && isfile(dataFile)
    saved = load(dataFile,'D');
    if isfield(saved.D,'deductibleSurface')
        D = saved.D;
    else
        D = computeData();      % refresh a cache from the older heatmap design
        save(dataFile,'D');
    end
else
    D = computeData();
    save(dataFile,'D');
end

navy   = [22 53 76]/255;
copper = [202 112 74]/255;
teal   = [63 141 145]/255;
slate  = [129 145 158]/255;
muted  = [99 117 131]/255;
gridColor = [228 233 235]/255;
orangeFill = [245 229 219]/255;
tealFill = [229 240 239]/255;
font = 'Arial';                 % change once here if another font is preferred
fig = figure('Color','w','Units','inches','Position',[0.7 0.7 17 7.6], ...
    'Name','Deductible insurance: maximum-rate bridge','NumberTitle','off');
set(fig,'PaperUnits','inches','PaperPosition',[0 0 17 7.6], ...
    'PaperSize',[17 7.6],'InvertHardcopy','off');

figureText(fig,[.060 .918 .75 .046], ...
    'A maximum-rate bridge in deductible insurance',22,navy,'bold',font);
figureText(fig,[.060 .873 .75 .034], ...
    'From rank-by-rank choices to a menu for two-dimensional buyer types', ...
    12,muted,'normal',font);
stamp = figureText(fig,[.775 .924 .170 .028], ...
    'NUMERICAL ILLUSTRATION',8.5,muted,'normal',font);
stamp.HorizontalAlignment = 'right';
annotation(fig,'line',[.060 .945],[.853 .853],'Color',gridColor,'LineWidth',1);

panelTitle(fig,.060,'A   Deductible path', ...
    'Pointwise choice and the feasible bridge',navy,muted,font);
panelTitle(fig,.412,'B   Bridge balance', ...
    'The intercept solves F(c) = 0',navy,muted,font);
panelTitle(fig,.700,'C   The allocation surface', ...
    'Actual deductibles, with diagonal path h_c',navy,muted,font);

% A: close-up of the menu path; the separate strip makes its adjustment legible.
ax1 = axes(fig,'Position',[.060 .348 .285 .382]);
hold(ax1,'on');
styleAxes(ax1,navy,muted,font,gridColor,true);
patch(ax1,[D.alpha D.beta D.beta D.alpha],[.445 .445 .555 .555], ...
    [251 246 241]/255,'EdgeColor','none','HandleVisibility','off');
bridgeQ = interp1(D.tGrid,D.qGrid,D.bridgeT,'pchip');
bridgeH = D.cStar-D.K*D.bridgeT;
patch(ax1,[D.bridgeT(:);flipud(D.bridgeT(:))], ...
    [bridgeQ(:);flipud(bridgeH(:))],orangeFill, ...
    'EdgeColor','none','HandleVisibility','off');
hLine = plot(ax1,D.tGrid,D.hGrid,'-','Color',navy,'LineWidth',2.3);
qLine = plot(ax1,D.tGrid,D.qGrid,'--','Color',slate,'LineWidth',1.8);
bLine = plot(ax1,D.bridgeT,bridgeH,'-','Color',copper,'LineWidth',2.9);
for contact = [D.alpha D.beta]
    xline(ax1,contact,':','Color',copper,'LineWidth',.8, ...
        'HandleVisibility','off');
    scatter(ax1,contact,D.cStar-D.K*contact,28,copper,'filled', ...
        'MarkerEdgeColor','w','LineWidth',.8,'HandleVisibility','off');
end
set(ax1,'XLim',[.49 .67],'YLim',[.445 .555], ...
    'XTick',[.50 .55 .60 .65],'YTick',[.45 .50 .55],'XTickLabel',[]);
ylabel(ax1,'Deductible');
legend(ax1,[qLine hLine bLine], ...
    {'Pointwise choice {\it q}','Computed path {\it h_c}', ...
     'Maximum-rate bridge'},'Location','southwest','Box','off', ...
     'FontName',font,'FontSize',9,'TextColor',navy);
text(ax1,D.alpha,.548,'\alpha','Color',copper, ...
    'HorizontalAlignment','center','FontSize',11);
text(ax1,D.beta,.548,'\beta','Color',copper, ...
    'HorizontalAlignment','center','FontSize',11);

axGap = axes(fig,'Position',[.060 .180 .285 .105]);
hold(axGap,'on');
styleAxes(axGap,navy,muted,font,gridColor,true);
gap = 1e3*(D.hGrid-D.qGrid);
shadeToZero(axGap,D.tGrid,max(gap,0),orangeFill);
shadeToZero(axGap,D.tGrid,min(gap,0),tealFill);
plot(axGap,D.tGrid,gap,'Color',navy,'LineWidth',1.45);
yline(axGap,0,'Color',[168 181 191]/255,'LineWidth',.7);
for contact = [D.alpha D.beta]
    xline(axGap,contact,':','Color',copper,'LineWidth',.7);
end
set(axGap,'XLim',[.49 .67],'YLim',[-3.8 3.8], ...
    'XTick',[.50 .55 .60 .65],'YTick',[-3 0 3]);
xtickformat(axGap,'%.2f');
xlabel(axGap,'Contract rank {\it t}');
ylabel(axGap,'10^3 (h_c - q)','Interpreter','tex');

% B: the scalar bridge equation, with the signs visible.
ax2 = axes(fig,'Position',[.412 .245 .225 .485]);
hold(ax2,'on');
styleAxes(ax2,navy,muted,font,gridColor,true);
scaledF = 1e9*D.fGrid;
shadeToZero(ax2,D.cGrid,max(scaledF,0),tealFill);
shadeToZero(ax2,D.cGrid,min(scaledF,0),orangeFill);
plot(ax2,D.cGrid,scaledF,'Color',navy,'LineWidth',2.4);
yline(ax2,0,'Color',[168 181 191]/255,'LineWidth',.8);
xline(ax2,D.cStar,'--','Color',copper,'LineWidth',1);
scatter(ax2,D.cStar,0,58,copper,'filled', ...
    'MarkerEdgeColor','w','LineWidth',1.2);
set(ax2,'XLim',[D.cLo D.cHi],'YLim',[-1.7 1.1], ...
    'XTick',[.964 .966 .968],'YTick',[-1.5 -1 -.5 0 .5 1]);
xtickformat(ax2,'%.3f');
ax2.XAxis.Exponent = 0;
xlabel(ax2,'Bridge intercept {\it c}');
ylabel(ax2,'10^9 F(c)','Interpreter','tex');
text(ax2,.10,.70,'F(c) > 0','Units','normalized','Color',teal,'FontSize',11);
text(ax2,.57,.15,'F(c) < 0','Units','normalized','Color',copper,'FontSize',11);
plot(ax2,[D.cStar D.cStar+.00035],[0 .24], ...
    'Color',copper,'LineWidth',.8);
text(ax2,D.cStar+.00042,.28,sprintf('c = %.5f',D.cStar), ...
    'Color',copper,'FontSize',10,'VerticalAlignment','middle');

% C: actual deductibles on the full type square, with d(t,t)=h_c(t).
ax3 = axes(fig,'Position',[.675 .205 .310 .535]);
drawSurfacePanel(ax3,D,navy,copper,muted,font,gridColor,10);
cb = colorbar(ax3,'southoutside');
ax3.Position = [.675 .205 .310 .535];
cb.Position = [.725 .145 .220 .015];
set(cb,'Color',muted,'Ticks',[.45 .50 .55], ...
    'FontName',font,'FontSize',9,'LineWidth',.5);
cb.Label.String = 'Actual deductible d(\theta,\varphi)';
cb.Label.Interpreter = 'tex';
cb.Label.FontSize = 10;
cb.Label.Color = navy;

annotation(fig,'line',[.060 .945],[.080 .080], ...
    'Color',gridColor,'LineWidth',1);
figureText(fig,[.060 .023 .62 .034], ...
    '\epsilon = 2 \times 10^{-8}     \eta = 10^{-6}     K = 0.8     J = [0.45, 0.55]', ...
    10,muted,'normal',font);
rightNote = figureText(fig,[.665 .023 .280 .034], ...
    'Independent uniform types on [0,1]^2',10,muted,'normal',font);
rightNote.HorizontalAlignment = 'right';

drawnow;
% print works with figure handles on older MATLAB releases as well.
print(fig,fullfile(here,'family-fancy-matlab.pdf'),'-dpdf','-painters');
print(fig,fullfile(here,'family-fancy-matlab.png'),'-dpng','-r300');

% A separate large view can be rotated interactively and saved as a .fig.
surfaceFig = figure('Color','w','Units','inches','Position',[1 1 10.4 8.2], ...
    'Name','Allocation surface and reference-diagonal path','NumberTitle','off');
set(surfaceFig,'PaperUnits','inches','PaperPosition',[0 0 10.4 8.2], ...
    'PaperSize',[10.4 8.2],'InvertHardcopy','off');
figureText(surfaceFig,[.065 .918 .85 .047], ...
    'The insurance allocation surface',22,navy,'bold',font);
figureText(surfaceFig,[.065 .870 .86 .035], ...
    'A menu for two-dimensional buyer types, with its diagonal path highlighted', ...
    12,muted,'normal',font);
largeAx = axes(surfaceFig,'Position',[.025 .130 .810 .710]);
drawSurfacePanel(largeAx,D,navy,copper,muted,font,gridColor,12);
largeBar = colorbar(largeAx,'eastoutside');
largeAx.Position = [.025 .130 .810 .710];
largeBar.Position = [.875 .300 .018 .390];
set(largeBar,'Ticks',[.45 .50 .55],'Color',muted, ...
    'FontSize',10,'FontName',font);
largeBar.Label.String = 'Deductible';
largeBar.Label.FontSize = 11;
largeBar.Label.Color = navy;
annotation(surfaceFig,'line',[.065 .930],[.100 .100], ...
    'Color',gridColor,'LineWidth',1);
figureText(surfaceFig,[.065 .035 .65 .035], ...
    '\theta, \varphi \in [0,1]     J = [0.45, 0.55]     K = 0.8', ...
    10,muted,'normal',font);
surfaceStamp = figureText(surfaceFig,[.680 .035 .250 .035], ...
    'NUMERICAL ILLUSTRATION',8.5,muted,'normal',font);
surfaceStamp.HorizontalAlignment = 'right';
rotate3d(surfaceFig,'on');
drawnow;
print(surfaceFig,fullfile(here,'family-surface-3d-matlab.pdf'),'-dpdf','-painters');
print(surfaceFig,fullfile(here,'family-surface-3d-matlab.png'),'-dpng','-r300');
savefig(surfaceFig,fullfile(here,'family-surface-3d-matlab.fig'));
fprintf('c=%.10f, alpha=%.8f, beta=%.8f\n',D.cStar,D.alpha,D.beta);
fprintf('Sampled rank slope min=%.6f; max |h-q|=%.7f\n', ...
    D.rankSlopeMin,max(abs(D.hGrid-D.qGrid)));
fprintf('Sampled error in d(t,t)=h(t): %.3e\n',D.diagonalError);
fprintf('Saved PDF and PNG in: %s\n',here);
end

function D = computeData()
p.eps = 2e-8;
p.eta = 1e-6;
p.K = 4/5;
p.a = 9/20;
p.b = 11/20;
p.sigma = 1/4;
[p.theta, p.thetaWeight] = gauss01(96);
[bridgeX, bridgeWeight] = gauss01(192);

% The local A=1, D=gamma formulas must apply at all evaluated heights.
assert(p.a-p.eps/4 > 449/1000 && p.b < 551/1000);

tGrid = linspace(0,1,1601);
qGrid = zeros(size(tGrid));
for i = 1:numel(tGrid)
    qGrid(i) = pointwiseChoice(tGrid(i),p);
end
rGrid = qGrid+p.K*tGrid;
turn = diff(sign(diff(rGrid)));
peaks = find(turn < 0)+1;
valleys = find(turn > 0)+1;
peaks = peaks(tGrid(peaks)>0.45 & tGrid(peaks)<0.65);
valleys = valleys(tGrid(valleys)>0.50 & tGrid(valleys)<0.75);
assert(numel(peaks)==1 && numel(valleys)==1, ...
    'The sampled pointwise path does not have the expected single bridge.');
t1 = tGrid(peaks); t2 = tGrid(valleys);
qAt = @(t) interp1(tGrid,qGrid,t,'pchip');
rAt = @(t) qAt(t)+p.K*t;
cLo = rAt(t2); cHi = rAt(t1);
assert(cLo<cHi && rAt(0)<cLo && cHi<rAt(1));
balance = @(c) bridgeBalance(c,rAt,t1,t2,bridgeX,bridgeWeight,p);
assert(balance(cLo)>0 && balance(cHi)<0);
cStar = fzero(balance,[cLo,cHi]);
[alpha,beta] = bridgeContacts(cStar,rAt,t1,t2);
hAt = @(t) bridgedPath(t,qAt,cStar,p.K,alpha,beta);
hGrid = hAt(tGrid);
assert(all(diff(hGrid)<1e-8),'Sampled bridge path is not decreasing.');

% The same grid on both axes represents the full square and its diagonal.
thetaGrid = unique(round([linspace(0,1,81),linspace(.48,.68,161),alpha,beta],14));
phiGrid = thetaGrid';
tRank = unique(round([linspace(0,1,1801),thetaGrid],14))';
hRank = hAt(tRank);
deductible = zeros(numel(phiGrid),numel(thetaGrid));
rankSlopeMin = inf;
for j = 1:numel(thetaGrid)
    prefAtRank = preferenceRoot(thetaGrid(j),tRank,hRank,p);
    rankSlopeMin = min(rankSlopeMin,min(diff(prefAtRank)./diff(tRank)));
    assert(all(diff(prefAtRank)>0), 'Sampled rank map is not increasing.');
    assert(prefAtRank(1)<=1e-10 && prefAtRank(end)>=1-1e-10);
    targetPhi = min(max(phiGrid,prefAtRank(1)),prefAtRank(end));
    assignedRank = interp1(prefAtRank,tRank,targetPhi,'linear');
    deductible(:,j) = hAt(assignedRank);
end
assert(rankSlopeMin>p.sigma,'Sampled rank margin is too small.');
diagonalError = max(abs(diag(deductible)-hAt(phiGrid)));
assert(diagonalError<1e-10,'The allocation surface misses d(t,t)=h(t).');

cGrid = linspace(cLo,cHi,121);
fGrid = arrayfun(balance,cGrid);
D = struct('tGrid',tGrid,'qGrid',qGrid,'hGrid',hGrid, ...
    'bridgeT',linspace(alpha,beta,401),'cGrid',cGrid,'fGrid',fGrid, ...
    'schemaVersion',2,'thetaGrid',thetaGrid,'phiGrid',phiGrid, ...
    'deductibleSurface',deductible,'diagonalT',tGrid,'diagonalH',hGrid, ...
    'diagonalError',diagonalError, ...
    'cStar',cStar,'alpha',alpha,'beta',beta,'cLo',cLo,'cHi',cHi, ...
    'eps',p.eps,'eta',p.eta,'K',p.K,'a',p.a,'b',p.b, ...
    'rankSlopeMin',rankSlopeMin);
end

function [x,w] = gauss01(n)
% Golub--Welsch rule on [0,1], avoiding a toolbox dependency.
j = (1:n-1)';
off = j./sqrt(4*j.^2-1);
J = diag(off,1)+diag(off,-1);
[V,D] = eig(J);
[raw,order] = sort(diag(D));
x = (raw+1)/2;
w = V(1,order)'.^2;
end

function out = tauLocal(u)
x = u-0.5;
out = 7/12-x-200*x.^3;
end

function out = gammaLocal(u)
s = tauLocal(u);
out = (2*s-1)./(2*s-3*s.^2);
end

function out = gammaPrime(u)
x = u-0.5;
s = tauLocal(u);
n = 2*s-1;
d = 2*s-3*s.^2;
ds = (2*d-n.*(2-6*s))./d.^2;
out = ds.*(-1-600*x.^2);
end

function out = preferenceRoot(theta,t,z,p)
t = t(:); z = z(:);
Htheta = z-p.eps*theta.*z.*(1-z);
Ht = z-p.eps*t.*z.*(1-z);
gammaH = gammaLocal(Htheta);
rhs = (Htheta-Ht)/p.eta+t+gammaLocal(Ht).*t.^2;
disc = 1+4*gammaH.*rhs;
assert(all(disc>0),'Preference-root discriminant is nonpositive.');
out = 2*rhs./(1+sqrt(disc));
end

function out = marginalG(t,z,p)
t = t(:); z = z(:);
if isscalar(t), t = repmat(t,size(z)); end
if isscalar(z), z = repmat(z,size(t)); end
assert(numel(t)==numel(z));
Htheta = z-p.eps*(z.*(1-z))*p.theta';
Ht = z-p.eps*t.*z.*(1-z);
gammaH = gammaLocal(Htheta);
rhs = (Htheta-Ht)/p.eta+t+gammaLocal(Ht).*t.^2;
disc = 1+4*gammaH.*rhs;
assert(all(disc(:)>0),'Preference-root discriminant is nonpositive.');
root = 2*rhs./(1+sqrt(disc));
wt = p.eps*z.*(1-z)+p.eta*(1+2*t.*gammaLocal(Ht) ...
    -p.eps*t.^2.*gammaPrime(Ht).*z.*(1-z));
omega = zeros(size(root));
omega(root<=0) = 1;
inside = root>0 & root<1;
u = root(inside); g = gammaH(inside);
omega(inside) = (1-2*u+2*g.*u-3*g.*u.^2)./(1+2*g.*u);
out = wt.*(omega*p.thetaWeight);
end

function z = pointwiseChoice(t,p)
if t<=1e-12, z=p.b; return; end
if t>=1-1e-12, z=p.a; return; end
if marginalG(t,p.b,p)>=0, z=p.b; return; end
if marginalG(t,p.a,p)<=0, z=p.a; return; end
z = fzero(@(v) marginalG(t,v,p),[p.a p.b]);
end

function [alpha,beta] = bridgeContacts(c,rAt,t1,t2)
alpha = fzero(@(t) rAt(t)-c,[0 t1]);
beta = fzero(@(t) rAt(t)-c,[t2 1]);
end

function f = bridgeBalance(c,rAt,t1,t2,x,w,p)
[alpha,beta] = bridgeContacts(c,rAt,t1,t2);
t = alpha+(beta-alpha)*x;
z = c-p.K*t;
f = (beta-alpha)*sum(w.*marginalG(t,z,p));
end

function h = bridgedPath(t,qAt,c,K,alpha,beta)
h = qAt(t);
middle = t>=alpha & t<=beta;
h(middle) = c-K*t(middle);
end


function styleAxes(ax,navy,muted,font,gridColor,showGrid)
set(ax,'Color','w','FontName',font,'FontSize',10, ...
    'XColor',muted,'YColor',muted,'Box','off','LineWidth',.7, ...
    'TickDir','out','TickLength',[.012 .012],'Layer','top');
ax.XLabel.FontSize = 11; ax.YLabel.FontSize = 11;
ax.XLabel.Color = navy; ax.YLabel.Color = navy;
if showGrid
    ax.YGrid = 'on'; ax.XGrid = 'off';
    ax.GridColor = gridColor; ax.GridAlpha = 1;
else
    grid(ax,'off');
end
end

function h = figureText(fig,pos,str,size,color,weight,font)
h = annotation(fig,'textbox',pos,'String',str,'EdgeColor','none', ...
    'Margin',0,'FontName',font,'FontSize',size,'Color',color, ...
    'FontWeight',weight,'VerticalAlignment','middle','Interpreter','tex');
end

function panelTitle(fig,x,titleText,subtitle,navy,muted,font)
figureText(fig,[x .790 .29 .030],titleText,13.5,navy,'bold',font);
figureText(fig,[x .752 .29 .031],subtitle,10.5,muted,'normal',font);
end

function shadeToZero(ax,x,y,color)
x = x(:); y = y(:);
patch(ax,[x;flipud(x)],[zeros(size(y));flipud(y)],color, ...
    'EdgeColor','none','HandleVisibility','off');
end

function drawSurfacePanel(ax,D,navy,copper,muted,font,gridColor,fontSize)
[X,Y] = meshgrid(D.thetaGrid,D.phiGrid);
hold(ax,'on');
plot3(ax,[0 1],[0 1],[.435 .435],'--', ...
    'Color',[129 145 158]/255,'LineWidth',1);
surf(ax,X,Y,D.deductibleSurface,'EdgeColor','none','FaceColor','interp');
row = 1:18:numel(D.phiGrid);
col = 1:20:numel(D.thetaGrid);
mesh(ax,X(row,col),Y(row,col),D.deductibleSurface(row,col), ...
    'FaceColor','none','EdgeColor',[185 204 205]/255,'LineWidth',.35);
% The highlighted line uses the true heights, without any vertical offset.
plot3(ax,D.diagonalT,D.diagonalT,D.diagonalH,'Color','w','LineWidth',5.2);
plot3(ax,D.diagonalT,D.diagonalT,D.diagonalH,'Color',copper,'LineWidth',2.8);
plot3(ax,D.bridgeT,D.bridgeT,D.cStar-D.K*D.bridgeT, ...
    'Color',copper,'LineWidth',4);
for contact = [D.alpha D.beta]
    scatter3(ax,contact,contact,D.cStar-D.K*contact,34,copper,'filled', ...
        'MarkerEdgeColor','w','LineWidth',.9);
end
colormap(ax,allocationMap(256)); caxis(ax,[D.a D.b]);
set(ax,'XLim',[0 1],'YLim',[0 1],'ZLim',[.435 .56], ...
    'XTick',.5,'YTick',.5,'ZTick',[.45 .50 .55], ...
    'FontName',font,'FontSize',fontSize-1, ...
    'XColor',muted,'YColor',muted,'ZColor',muted, ...
    'Box','off','GridColor',gridColor,'GridAlpha',1, ...
    'LineWidth',.7,'Color','w','SortMethod','childorder');
grid(ax,'on'); pbaspect(ax,[1 1 .60]);
view(ax,45,26); camproj(ax,'orthographic');
% The path begins at the upper-left surface corner (0,0).
% The remaining base labels are ordered (theta,phi) coordinate pairs.
text(ax,0,0,D.b,'(0,0)','Color',navy,'FontName',font, ...
    'FontSize',fontSize,'HorizontalAlignment','right', ...
    'VerticalAlignment','bottom');
for corner = [1 0; 0 1; 1 1]'
    text(ax,corner(1),corner(2),.435, ...
        sprintf('(%d,%d)',corner(1),corner(2)), ...
        'Color',navy,'FontName',font,'FontSize',fontSize-1, ...
        'HorizontalAlignment','center','VerticalAlignment','top');
end
xlabel(ax,'Loss-exposure type \theta','FontSize',fontSize,'Color',navy);
ylabel(ax,'Preference type \varphi','FontSize',fontSize,'Color',navy);
zlabel(ax,'Deductible','FontSize',fontSize,'Color',navy);
text(ax,.04,.96,'d(t,t) = h_c(t)','Units','normalized', ...
    'Color',copper,'FontSize',fontSize+1,'Interpreter','tex');
text(ax,.04,.91,'Coordinates: (\theta,\varphi)','Units','normalized', ...
    'Color',muted,'FontSize',fontSize-1,'Interpreter','tex');
end

function cmap = allocationMap(n)
anchors = [22 53 76;46 110 132;117 170 169;208 226 220;247 244 233]/255;
cmap = interp1(linspace(0,1,size(anchors,1)),anchors,linspace(0,1,n));
end

