function plotFolder = replot_case(folder,varargin)
% REPLOT_CASE Redraw saved results without running propagation or inversion.
%   replot_case                         Choose a results folder interactively.
%   replot_case('results_steeper_dips_4interface')
%   replot_case('dipping_6interface')   Case names and full paths also work.
%   replot_case('all')                 Redraw all cases.
%   replot_case('all',[],true)         Preview folders only.
% PNGs are replaced only in figures_300dpi. Source MAT, CSV and FIG files
% stay unchanged. A failed panel group produces a warning and later groups run.
here = fileparts(mfilename('fullpath'));
if nargin > 0 && strcmp(folder,'all')
    plotFolder = replot_all_cases(varargin{:});
    return
end
assert(isempty(varargin),'Extra arguments are only supported in batch mode.');
if nargin == 0
    folder = uigetdir(here,'Select a results folder');
    if isequal(folder,0), plotFolder = ''; return; end
end
folder = char(folder);
if ~isfolder(folder)
    if ~startsWith(folder,'results_'), folder = ['results_' folder]; end
    folder = fullfile(here,folder);
end
assert(isfolder(folder),'Results folder does not exist: %s',folder);
[~,info] = fileattrib(folder);
folder = info.Name;
wave = fullfile(folder,'stage_01');
files = dir(fullfile(wave,'wavefields_run_*.mat'));
pairFolder = fullfile(folder,'stage_03');
joint = fullfile(folder,'stage_04','joint_result.mat');
assert(~isempty(files) || isfolder(pairFolder) || isfile(joint),'No saved stages in %s',folder);
plotFolder = fullfile(folder,'figures_300dpi');
if ~isfolder(plotFolder), mkdir(plotFolder); end
fprintf('Replotting %s\n',folder);
base.generationRecordPath = fullfile(wave,'generation_record.mat');
[truth,limits] = joint_plot_reference(base);
if isempty(truth)
    warning('No generation record. True model and velocity difference unavailable.');
else
    s = load(base.generationRecordPath,'generationRecord');
    g = s.generationRecord;
    renderGroup('Generating model',@() plot_generation_subsurface(g.earth,g.acquisition,g.numerics,plotFolder));
end

dataset.runs = cell(1,numel(files));
peak = realmin;
for e = 1:numel(files)
    s = load(fullfile(wave,files(e).name),'dataset');
    f = s.dataset.runs{1};
    dataset.runs{e} = f;
    peak = max([peak;abs(f.pDown(:));abs(f.pUp(:))]);
    renderGroup(files(e).name,@() plot_saved_focusing_seismograms(s.dataset,struct('outputDirectory',plotFolder)));
end
if ~isempty(files)
    renderGroup('All wavefields',@() plot_focusing_stack(dataset,plotFolder));
    base.xBounds = [min(f.x) max(f.x)];
    path = fullfile(folder,'stage_02','tracking_diagnostics.mat');
    if isfile(path)
        renderGroup('Stage 02',@() plotTracks(dataset,peak,path,plotFolder));
    end
else
    warning('No saved wavefields. Skipping pressure and arrival plots.');
end
clear dataset s f
cloud = fullfile(pairFolder,'live_plot_points.csv');
base.pointCloud = table;
if isfile(cloud), base.pointCloud = readtable(cloud); end
if isfile(fullfile(pairFolder,'cancellation_data.mat'))
    s = load(fullfile(pairFolder,'cancellation_data.mat'),'data');
    xi = s.data.xi;
    base.xBounds = [min(xi) max(xi)];
    clear s
    path = fullfile(pairFolder,'layer_stripping_result.mat');
    if isfile(path)
        s = load(path,'strippingResult');
        renderGroup('Stage 03 model',@() pair_plot_recovered_model(s.strippingResult.model,xi,plotFolder,limits));
        renderGroup('Stage 03 rays',@() pair_plot_fitted_rays(s.strippingResult,xi,plotFolder,pairFolder));
    end
end
% The live stripping plot contains transient search history stored in the FIG.
live = fullfile(pairFolder,'stage_03_live_interfaces.fig');
if isfile(live)
    renderGroup('Stage 03 live',@() exportLive(live,plotFolder));
elseif isfolder(pairFolder)
    warning('Missing Stage 03 live figure: %s',live);
end
if isfile(joint)
    s = load(joint,'result');
    r = s.result;
    renderGroup('Stage 04 final',@() joint_plot_final_model(r,base,plotFolder,truth,limits));
    renderGroup('Stage 04 joint',@() plotJoint(r,base,limits,plotFolder));
else
    fprintf('No completed Stage 04 result. Skipping joint and final plots.\n');
end
fprintf('Output folder: %s\n',plotFolder);
end

function renderGroup(label,draw)
try
    draw();
catch err
    warning('replot_case:Skipped','%s skipped: %s',label,err.message);
end
end

function exportLive(path,folder)
fig = openfig(path,'new','invisible');
cleanup = onCleanup(@() delete(fig));
label_live_interfaces(fig,folder);
exportPNG(fig,fullfile(folder,'stage_03_live_interfaces.png'));
end

function exportPNG(fig,path)
set(fig,'PaperPositionMode','auto');
drawnow;
print(fig,path,'-dpng','-r300');
[~,name] = fileparts(path);
fprintf('  Saved %s.png\n',name);
end

function plotTracks(dataset,displayPeak,path,folder)
s = load(path,'diagnostics');
d = s.diagnostics;
n = numel(dataset.runs);
fig = figure('Visible','off','Color','w','Position',[40 40 1450 max(750,320*n)]);
cleanup = onCleanup(@() delete(fig));
layout = tiledlayout(fig,n,2,'TileSpacing','compact');
for e = 1:n
    f = dataset.runs{e};
    for component = 1:2
        if component==1, P=f.pDown; label='Down'; else, P=f.pUp; label='Up'; end
        c = d(d.experiment_id==e & d.component==component,:);
        cf_plot(nexttile(layout),f,P,displayPeak,c,e,label,false);
    end
end
 title(layout,stage_case_title(2,folder),'Interpreter','none');
 subtitle(layout, ...
  'Chosen features: blue = first window; magenta = last window; grey = intermediate/unresolved (not primary-reflection picks)');
 allAxes=findall(fig,'Type','axes');for j=1:numel(allAxes),allAxes(j).Toolbar.Visible='off';end

exportPNG(fig,fullfile(folder,'stage_02_automatic_packets.png'));
end

function plotJoint(r,base,limits,folder)
view = joint_live_init(base,r.initialModel,limits,folder);
cleanup = onCleanup(@() delete(view.fig));
message = sprintf('%s | fixed-evidence data rank %d / %d',strrep(r.status,'_',' '), ...
    r.fixedEvidenceModelRank,r.modelParameterCount);
joint_live_draw(view,r.model,message);
exportPNG(view.fig,fullfile(folder,'stage_04_joint_live.png'));
end

function ffs_export_figure(fig,path)
ffs_style_figure(fig);drawnow;exportPNG(fig,path);
end
function ffs_style_figure(fig)
% Figure-local style; never modifies the user's root graphics defaults.
set(fig,'Color','w','PaperPositionMode','auto');axes=findall(fig,'Type','axes');
for j=1:numel(axes),set(axes(j),'FontName','Arial','FontSize',10,'LineWidth',.8,'Box','on');end
legends=findall(fig,'Type','legend');for j=1:numel(legends),set(legends(j),'FontSize',9,'AutoUpdate','off','Interpreter','none');end
end
function [figures,info] = plot_saved_focusing_seismograms(dataset,options)
folder = options.outputDirectory;
if ~exist(folder,'dir'), mkdir(folder); end
figures = gobjects(0,1);
info = struct('outputFiles',{{}});
for run = 1:numel(dataset.runs)
    f = dataset.runs{run};
    limit = max([abs(f.pDown(:));abs(f.pUp(:));realmin]);
    fig = figure('Visible','off','Color','w','Name',sprintf('Stage 1 | Experiment %d | Finished signals',f.id), ...
        'NumberTitle','off','Position',[60 45 1100 850]);
cleanup = onCleanup(@() delete(fig));
    layout = tiledlayout(fig,2,1,'TileSpacing','compact','Padding','compact');
    fields = {f.pDown,f.pUp}; names = {'Downgoing focusing function','Upgoing focusing function'};
    for side = 1:2
        ax = nexttile(layout);
        draw_focusing_signal(ax,f,fields{side},limit);
        title(ax,sprintf('Experiment %d: %s',f.id,names{side}));
    end
    title(layout,stage_case_title(1,folder),'Interpreter','none');
    subtitle(layout,'Signed-log display reveals weak arrivals; saved pressure samples are unchanged.');
    file = fullfile(folder,sprintf('stage_01_focusingfunction_experiment_%02d.png',f.id));
    ffs_export_figure(fig,file);
    figures(end+1,1) = fig; info.outputFiles{end+1} = file; %#ok<AGROW>
end
end

%% All focusing experiments stacked on one shared display scale
function plot_focusing_stack(dataset,folder)
if ~exist(folder,'dir'), mkdir(folder); end
R = numel(dataset.runs); limit = realmin;
for run = 1:R
    f = dataset.runs{run}; limit = max([limit;abs(f.pDown(:));abs(f.pUp(:))]);
end
fig = figure('Visible','off','Color','w','Name','Stage 1 | All focusing functions', ...
    'NumberTitle','off','Position',[65 35 1350 max(650,280*R)]);
cleanup = onCleanup(@() delete(fig));
layout = tiledlayout(fig,R,2,'TileSpacing','compact','Padding','compact');
for run = 1:R
    f = dataset.runs{run}; fields = {f.pDown,f.pUp}; names = {'Downgoing','Upgoing'};
    for side = 1:2
        ax = nexttile(layout); draw_focusing_signal(ax,f,fields{side},limit);
        title(ax,sprintf('Experiment %d | %s',f.id,names{side}));
    end
end
 title(layout,stage_case_title(1,folder),'Interpreter','none');
 subtitle(layout,'Left: downgoing. Right: upgoing. All panels share the same amplitude scale and signed-log compression.');
ffs_export_figure(fig,fullfile(folder,'stage_01_all_focusing_functions.png'));
end

function draw_focusing_signal(ax,f,pressure,limit)
p0 = limit*1e-5;
imagesc(ax,f.x/1000,f.t,sign(pressure).*log10(1+abs(pressure)/p0));
clim(ax,[-1 1]*log10(1+limit/p0));
colormap(ax,interp1([0 .5 1],[.08 .22 .65;1 1 1;.72 .12 .08],linspace(0,1,257)));
set(ax,'YDir','reverse'); xlabel(ax,'Surface position x (km)');
ylabel(ax,'Time relative to focal emission (s)');
hold(ax,'on'); yline(ax,0,'k:','Focal emission t = 0','HandleVisibility','off');
cb = colorbar(ax); cb.Label.String = 'sign(p) log10(1 + |p| / p0)';
text(ax,.01,.03,sprintf('Display reference p0 = %.3g; peak scale = %.3g a.u.',p0,limit), ...
    'Units','normalized','BackgroundColor','w','FontSize',9,'VerticalAlignment','bottom');
end

%% Show the generating Earth before any wavefield calculation
function plot_generation_subsurface(earth,acquisition,numerics,folder)
if ~exist(folder,'dir'), mkdir(folder); end
x = linspace(-numerics.nx/2*numerics.dx,(numerics.nx/2-1)*numerics.dx,501);
z = linspace(0,1.12*max(acquisition.trueFoci(:,2)),301).';
model = earth; model.foci = acquisition.trueFoci;
fig = figure('Visible','off','Color','w','Name','Stage 1 | Generation subsurface','NumberTitle','off', ...
    'Position',[45 45 1200 650]);
cleanup = onCleanup(@() delete(fig));
ax = axes(fig); draw_velocity_section(ax,model,x,z,[min(earth.velocities)-100 max(earth.velocities)+100], ...
    stage_case_title(1,folder));
coneColours = lines(size(acquisition.trueFoci,1));
for run = 1:size(acquisition.trueFoci,1)
    f = acquisition.trueFoci(run,:);
    % Simple straight visual guides for the focal angular taper.
    angles = [numerics.thetaPass numerics.thetaStop];
    styles = {'--',':'};
    for edge = 1:2
        for side = [-1 1]
            plot(ax,[f(1) f(1)+side*f(2)*tand(angles(edge))]/1000, ...
                [f(2) 0]/1000,styles{edge},'Color',coneColours(run,:), ...
                'LineWidth',1.3,'HandleVisibility','off');
        end
    end
    text(ax,f(1)/1000,f(2)/1000,sprintf('  F%d',run),'FontWeight','bold');
    plot(ax,acquisition.nominalSurfaceIntervals(run,:)/1000,[0 0],'-','LineWidth',4, ...
        'Color',[.15 .15 .15],'HandleVisibility','off');
end
subtitle(ax,{'Black: interfaces. Stars: prescribed foci. Surface bars: nominal apertures.', ...
    sprintf('Straight cone guides: dashed = %g deg; dotted = %g deg (from vertical).', ...
    numerics.thetaPass,numerics.thetaStop)});
ffs_export_figure(fig,fullfile(folder,'stage_01_generation_subsurface.png'));
end

function draw_velocity_section(ax,model,x,z,limits,label)
if limits(1)==limits(2), limits=limits+[-1 1]; end
if isfield(model,'slopes'), slopes=model.slopes; else, slopes=tand(model.dips); end
velocity = model.velocities(1)*ones(numel(z),numel(x));
for layer = 1:numel(model.depths)
    velocity(z(:)>=model.depths(layer)+slopes(layer)*x(:).') = model.velocities(layer+1);
end
imagesc(ax,x/1000,z/1000,velocity); clim(ax,limits); colormap(ax,parula(256));
set(ax,'YDir','reverse'); hold(ax,'on');
for layer = 1:numel(model.depths)
    plot(ax,x/1000,(model.depths(layer)+slopes(layer)*x)/1000,'k-','LineWidth',1.1,'HandleVisibility','off');
end
boundaries = [0 model.depths(:).' max(z)];
for layer = 1:numel(model.velocities)
    text(ax,mean(x)/1000,mean(boundaries(layer:layer+1))/1000, ...
        sprintf('%.0f m/s',model.velocities(layer)),'HorizontalAlignment','center', ...
        'BackgroundColor','w','Margin',2,'FontWeight','bold');
end
if isfield(model,'foci')
    h = plot(ax,model.foci(:,1)/1000,model.foci(:,2)/1000,'p','MarkerSize',13, ...
        'MarkerFaceColor',[1 .6 .1],'MarkerEdgeColor','k');
    legend(ax,h,{'Focusing points'},'Location','southoutside');
end
xlabel(ax,'Horizontal position x (km)'); ylabel(ax,'Depth z (km)'); title(ax,label,'Interpreter','none');
cb = colorbar(ax); cb.Label.String = 'P-wave velocity (m/s)';
xlim(ax,[min(x) max(x)]/1000); ylim(ax,[min(z) max(z)]/1000);
end
function cf_plot(ax,f,P,limit,c,e,label,showRejected)
p0=limit*1e-5;imagesc(ax,f.x/1000,f.t,sign(P).*log10(1+abs(P)/p0));
clim(ax,[-1 1]*log10(1+limit/p0));colormap(ax,interp1([0 .5 1],[.08 .22 .65;1 1 1;.72 .12 .08],linspace(0,1,257)));
set(ax,'YDir','reverse');hold(ax,'on');cb=colorbar(ax);cb.Label.String='Signed-log pressure (Stage 1 scale)';
if showRejected
 bad=c.reason~="accepted"&c.envelope_amplitude>=c.detection_threshold;
 plot(ax,c.x_m(bad)/1000,c.peak_time_s(bad),'x','Color',[.85 .5 .1],'MarkerSize',3);
end
for id=unique(c.track_id(c.reason=="accepted")).'
 ids=find(c.track_id==id&c.reason=="accepted");[~,order]=sort(c.x_m(ids));ids=ids(order);
 plot(ax,c.x_m(ids)/1000,c.time_s(ids),'-','Color',[.05 .55 .2],'LineWidth',.7);
end
for j=find(c.selected_packet).'
 colour=[.45 .45 .45];marker='.';
 if c.event_window_role(j)=="first",colour=[0 .25 .8];marker='o';
 elseif c.event_window_role(j)=="last",colour=[.75 0 .65];marker='d';end
 xx=c.x_m(j)+[-40 40];plot(ax,xx/1000,c.time_s(j)+c.slowness_s_m(j)*(xx-c.x_m(j)),'-','Color',colour);
 plot(ax,c.x_m(j)/1000,c.time_s(j),marker,'Color',colour,'MarkerSize',4);
end
yline(ax,0,'k:','HandleVisibility','off');xlabel(ax,'Surface x (km)');ylabel(ax,'Focusing time (s)');title(ax,sprintf('Experiment %d | %s',e,label));
end
function pair_plot_fitted_rays(result,xi,plotFolder,output)
model=result.model;K=numel(model.depths);
if K==0,return;end
x=[min(xi) max(xi)];
interfaces=model.depths(:)+tand(model.dips(:))*x;
fig=figure('Visible','off','Color','w','Name','Stage 03 | Fitted ray pairs', ...
 'NumberTitle','off','Position',[90 80 1200 740]);
cleanup = onCleanup(@() delete(fig));
layout=tiledlayout(fig,ceil(K/2),min(K,2),'TileSpacing','compact','Padding','compact');
title(layout,stage_case_title(3,plotFolder),'Interpreter','none');
parentDepths=[0 model.depths];parentDips=[0 model.dips];
for k=1:K
 ax=nexttile(layout);hold(ax,'on');grid(ax,'on');
 pair=result.pairs(result.pairs.interface==k&result.pairs.training& ...
  string(result.pairs.cancellation_direction)~="unclassified",:);
 picks=readtable(fullfile(output,sprintf('stripping_%02d_fresh_packets.csv',k)));
 a=parentDips(k);z0=parentDepths(k);
 h=(model.depths(k)-z0)*(cosd(a)-tand(model.dips(k)-a)*sind(a));
 [~,~,~,~,hitX,hitZ]=pair_plane_residual([h model.dips(k)-a],pair,picks,model.velocities(k));
 startX=[picks.x_m(pair.source_packet) picks.x_m(pair.receiver_packet)];
 parentZ=z0+tand(a)*x;
 plot(ax,x/1000,parentZ/1000,':','Color',[.35 .35 .35],'HandleVisibility','off');
 plot(ax,x/1000,interfaces(k,:)/1000,'k-','LineWidth',1.4,'HandleVisibility','off');
 colors=[.12 .36 .67;.80 .28 .12];
 labels={'Downgoing','Upgoing'};
 for leg=1:2
  localX=[startX(:,leg) hitX(:,leg) nan(height(pair),1)].';
  localZ=[zeros(height(pair),1) hitZ(:,leg) nan(height(pair),1)].';
  rayX=cosd(a)*localX-sind(a)*localZ;
  rayZ=z0+sind(a)*localX+cosd(a)*localZ;
  plot(ax,rayX(:)/1000,rayZ(:)/1000,'Color',colors(leg,:),'DisplayName',labels{leg});
 end
 set(ax,'YDir','reverse','Box','on','Layer','top');
 title(ax,sprintf('Interface %d | %d training pairs',k,height(pair)));
 xlabel(ax,'Horizontal position (km)');ylabel(ax,'Depth (km)');
 legend(ax,'Location','best');
end
exportPNG(fig,fullfile(plotFolder,'stage_03_fitted_rays.png'));

end

function pair_plot_recovered_model(model,xi,plotFolder,velocityLimits)
x=[min(xi) max(xi)];
interfaces=model.depths(:)+tand(model.dips(:))*x;
bottom=max([0;interfaces(:)])+400;
edges=[0 0;interfaces;bottom bottom];
fig=figure('Visible','off','Color','w','Name','Stage 03 | Recovered subsurface', ...
 'NumberTitle','off','Position',[80 70 1050 620]);
cleanup = onCleanup(@() delete(fig));
ax=axes(fig);hold(ax,'on');
for k=1:numel(model.velocities)
 patch(ax,x([1 2 2 1])/1000,[edges(k,:) fliplr(edges(k+1,:))]/1000, ...
  model.velocities(k),'FaceColor','flat','EdgeColor',[.2 .2 .2]);
 text(ax,mean(x)/1000,mean(mean(edges(k:k+1,:)))/1000, ...
  sprintf('%.1f m/s',model.velocities(k)),'HorizontalAlignment','center', ...
  'BackgroundColor','w','Margin',2);
end
colormap(ax,parula(256));clim(ax,velocityLimits);
cb=colorbar(ax);cb.Label.String='Velocity (m/s)';
xlim(ax,x/1000);ylim(ax,[0 bottom]/1000);
set(ax,'YDir','reverse','Box','on','Layer','top');
xlabel(ax,'Horizontal position (km)');ylabel(ax,'Depth (km)');
title(ax,stage_case_title(3,plotFolder),'Interpreter','none');
exportPNG(fig,fullfile(plotFolder,'stage_03_recovered_subsurface.png'));

end
function [r,hit,time,pt,hitX,hitZ]=pair_plane_residual(a,q,p,v)
s=q.source_packet;u=q.receiver_packet;pd=p.slowness_s_m(s);pu=p.slowness_s_m(u);qd=sqrt(max(eps,1/v^2-pd.^2));qu=sqrt(max(eps,1/v^2-pu.^2));b=tand(a(2));
zd=(a(1)+b*p.x_m(s))./(1-b*pd./qd);zu=(a(1)+b*p.x_m(u))./(1+b*pu./qu);
xd=p.x_m(s)+pd.*zd./qd;xu=p.x_m(u)-pu.*zu./qu;
td=zd./(v^2*qd);tu=zu./(v^2*qu);
r=[(xd-xu)/30,(td+tu-p.time_s(u)+p.time_s(s))/.006,(pu-pd-b*(qd+qu))/2e-5];
r(zd<=0|zu<=0,:)=1e4;hit=(xd+xu)/2;time=(p.time_s(s)+td+p.time_s(u)-tu)/2;
pt=(pd+pu+b*(qd-qu))/(2*hypot(1,b));
if nargout>4,hitX=[xd xu];hitZ=[zd zu];end
end
function [truth,velocityLimits]=joint_plot_reference(base)
truth=[];
velocityLimits=[1200 3000];
if isfile(base.generationRecordPath)
 reference=load(base.generationRecordPath,'generationRecord');
 truth=reference.generationRecord.earth;
 velocityLimits=[min(truth.velocities)-100 max(truth.velocities)+100];
end
end

function joint_plot_final_model(result,base,plotFolder,truth,velocityLimits)
model=result.model;
initial=result.initialModel;
x=base.xBounds(:).';
interfaces=model.depths(:)+tand(model.dips(:))*x;
bottom=max([0;interfaces(:)])+400;
if ~isempty(truth)
 trueInterfaces=truth.depths(:)+tand(truth.dips(:))*x;
 bottom=max(bottom,max(trueInterfaces(:))+400);
end
edges=[0 0;interfaces;bottom bottom];

fig=figure('Visible','off','Color','w','Name','Stage 04 | Recovered subsurface', ...
 'NumberTitle','off','Position',[80 70 1300 900]);
cleanup = onCleanup(@() delete(fig));
layout=tiledlayout(fig,2,2,'TileSpacing','compact','Padding','compact');
title(layout,stage_case_title(4,plotFolder),'Interpreter','none');
interfaceAx=nexttile(layout);hold(interfaceAx,'on');grid(interfaceAx,'on');
lines=joint_plot_interfaces(interfaceAx,x,initial,base.pointCloud);
for k=1:numel(lines)
 set(lines(k),'YData',interfaces(k,:)/1000,'DisplayName',sprintf('I%d recovered',k));
end
xlim(interfaceAx,x/1000);xlabel(interfaceAx,'Horizontal position (km)');
ylabel(interfaceAx,'Depth (km)');title(interfaceAx,'Recovered interfaces');
legend(interfaceAx,'Location','southoutside','NumColumns',3);

sectionAx=nexttile(layout);hold(sectionAx,'on');
for k=1:numel(model.velocities)
 patch(sectionAx,x([1 2 2 1])/1000,[edges(k,:) fliplr(edges(k+1,:))]/1000, ...
  model.velocities(k),'FaceColor','flat','EdgeColor',[.2 .2 .2]);
 text(sectionAx,mean(x)/1000,mean(mean(edges(k:k+1,:)))/1000, ...
  sprintf('%.1f m/s',model.velocities(k)),'HorizontalAlignment','center', ...
  'BackgroundColor','w','Margin',2);
end
colormap(sectionAx,parula(256));clim(sectionAx,velocityLimits);
cb=colorbar(sectionAx);cb.Label.String='Velocity (m/s)';
xlim(sectionAx,x/1000);xlabel(sectionAx,'Horizontal position (km)');
ylabel(sectionAx,'Depth (km)');title(sectionAx,'Recovered subsurface');

errorAx=nexttile(layout);
if isempty(truth)
 text(errorAx,.5,.5,'Generating model unavailable','Units','normalized','HorizontalAlignment','center');
else
 mapX=linspace(x(1),x(2),401);
 mapZ=linspace(0,bottom,501).';
 difference=joint_velocity_grid(model,mapX,mapZ)-joint_velocity_grid(truth,mapX,mapZ);
 imagesc(errorAx,mapX/1000,mapZ/1000,difference);
 clim(errorAx,[-100 100]);
 shades=linspace(0,1,129).';
 blue=[.12 .32 .65];red=[.7 .15 .12];
 colormap(errorAx,[blue+(1-blue).*shades;1+(red-1).*shades(2:end)]);
 cb=colorbar(errorAx);cb.Label.String='Velocity difference (m/s)';
end
xlim(errorAx,x/1000);xlabel(errorAx,'Horizontal position (km)');
ylabel(errorAx,'Depth (km)');title(errorAx,'Recovered minus true velocity');

profileAx=nexttile(layout);hold(profileAx,'on');grid(profileAx,'on');
joint_plot_velocity_profile(profileAx,model,bottom,'-',[.12 .29 .60],'Recovered');
if isempty(truth)
 title(profileAx,{'Velocity profile at x = 0','Generating model unavailable'});
else
 joint_plot_velocity_profile(profileAx,truth,bottom,'--',[.8 .27 .10],'True');
 title(profileAx,'Velocity profiles at x = 0');
end
xlabel(profileAx,'Velocity (m/s)');
ylabel(profileAx,'Depth (km)');
legend(profileAx,'Location','best');
axesList=[interfaceAx sectionAx errorAx profileAx];
set(axesList,'YDir','reverse','Box','on','YLim',[0 bottom]/1000,'Layer','top');
linkaxes(axesList,'y');

exportPNG(fig,fullfile(plotFolder,'stage_04_recovered_subsurface.png'));


end

function velocity=joint_velocity_grid(model,x,z)
layer=ones(numel(z),numel(x));
for k=1:numel(model.depths)
 layer=layer+(z>=model.depths(k)+tand(model.dips(k))*x);
end
velocity=model.velocities(layer);
end

function joint_plot_velocity_profile(ax,model,bottom,lineStyle,color,label)
depths=repelem([0 model.depths(:).' bottom],2)/1000;
plot(ax,repelem(model.velocities(:).',2),depths(2:end-1), ...
 'LineStyle',lineStyle,'Color',color,'LineWidth',2,'DisplayName',label);
end

function view=joint_live_init(base,initial,velocityLimits,folder)


fig=figure('Visible','off','Color','w','Name','Stage 04 | Joint refinement','Tag','Stage04_joint_view','NumberTitle','off','Position',[60 50 1250 800]);
layout=tiledlayout(fig,1,2,'TileSpacing','compact','Padding','compact');
title(layout,stage_case_title(4,folder),'Interpreter','none');
ax=nexttile(layout);hold(ax,'on');grid(ax,'on');
x=linspace(base.xBounds(1),base.xBounds(2),150);
lines=joint_plot_interfaces(ax,x,initial,base.pointCloud);
legend(ax,'Location','southoutside');
velocityAx=nexttile(layout);hold(velocityAx,'on');
layers=gobjects(1,numel(initial.velocities));
for k=1:numel(layers)
 layers(k)=patch(velocityAx,x([1 end end 1])/1000,zeros(1,4),initial.velocities(k), ...
  'FaceColor','flat','EdgeColor',[.2 .2 .2]);
end
colormap(velocityAx,parula(256));clim(velocityAx,velocityLimits);
cb=colorbar(velocityAx);cb.Label.String='Velocity (m/s)';
title(velocityAx,'Current velocity model');
axesList=[ax velocityAx];
set(axesList,'YDir','reverse','Box','on','XLim',base.xBounds/1000,'Layer','top');
for panel=axesList
 xlabel(panel,'Horizontal position (km)');ylabel(panel,'Depth (km)');
end
linkaxes(axesList,'xy');
initialInterfaces=initial.depths(:)+tand(initial.dips(:))*x([1 end]);
view=struct('fig',fig,'ax',ax,'lines',lines,'x',x,'layers',layers, ...
 'minimumBottom',max(initialInterfaces(:))+500);
joint_live_draw(view,initial,'Starting joint refinement');
drawnow;
end

function lines=joint_plot_interfaces(ax,x,initial,pointCloud)
lines=gobjects(1,numel(initial.depths));
if ~isempty(pointCloud)
 scatter(ax,pointCloud.x_m/1000,pointCloud.pair_depth_m/1000,15,[.3 .6 .4],'filled','DisplayName','Stage 03 locations under initial model');
end
for k=1:numel(initial.depths)
 plot(ax,x/1000,(initial.depths(k)+tand(initial.dips(k))*x)/1000,'--','Color',[.65 .65 .65],'HandleVisibility','off');
 lines(k)=plot(ax,x/1000,(initial.depths(k)+tand(initial.dips(k))*x)/1000,'-','LineWidth',1.6,'DisplayName',sprintf('I%d current model',k));
end
end
function joint_live_draw(view,model,message)
interfaces=model.depths(:)+tand(model.dips(:))*view.x;
for k=1:numel(view.lines),set(view.lines(k),'YData',interfaces(k,:)/1000);end
bottom=max(view.minimumBottom,max(interfaces(:))+500);
edges=[0 0;interfaces(:,[1 end]);bottom bottom];
for k=1:numel(view.layers)
 set(view.layers(k),'YData',[edges(k,:) fliplr(edges(k+1,:))]/1000,'CData',model.velocities(k));
end
ylim(view.ax,[0 bottom]/1000);
title(view.ax,message,'Interpreter','none');
end


function label = stage_case_title(stage,plotFolder)
% Read the case label from the results directory shared by all stages.
root = fileparts(plotFolder);
[~,name,ext] = fileparts(root);
name = regexprep([name ext],'^results_','');
if strcmp(name,'results'), name = 'Example model'; end
path = fullfile(root,'case_name.txt');
if isfile(path)
    custom = strtrim(fileread(path));
    if ~isempty(custom), name = custom; end
end
label = sprintf('Stage %02d: %s',stage,name);
end

function label_live_interfaces(fig,plotFolder)
% Replace the heading when opening a saved FIG, preserving the step status.
delete(findall(fig,'Tag','Stage03CaseTitle'));
annotation(fig,'textbox',[.02 .96 .96 .04],'Tag','Stage03CaseTitle', ...
    'String',stage_case_title(3,plotFolder),'Interpreter','none', ...
    'HorizontalAlignment','center','VerticalAlignment','middle', ...
    'EdgeColor','none','FontWeight','bold','FontSize',16);
end

function folders = replot_all_cases(parent,previewOnly)
here = fileparts(mfilename('fullpath'));
if nargin < 1 || isempty(parent)
    roots = {here};
else
    assert(isfolder(parent),'Parent directory does not exist: %s',parent);
    roots = {parent};
end
if nargin < 2, previewOnly = false; end
folders = cell(0,1);
for k = 1:numel(roots)
    entries = dir(fullfile(roots{k},'results*'));
    for item = entries(:).'
        if item.isdir && (strcmp(item.name,'results') || startsWith(item.name,'results_'))
            folders{end+1,1} = fullfile(item.folder,item.name); %#ok<AGROW>
        end
    end
end
fprintf('Found %d results folders.\n',numel(folders));
for k = 1:numel(folders)
    fprintf('[%d/%d] %s\n',k,numel(folders),folders{k});
    if previewOnly, continue; end
    try
        replot_case(folders{k});
    catch err
        warning('replot_all_cases:Skipped','Skipped %s. %s',folders{k},err.message);
    end
end
end
