% Dipping interface workflow.
%% STAGE 1: GENERATE FOCUSING WAVEFIELDS
% Units: metres, seconds, m/s, kg/m^3, degrees. Depth is positive down.
% Run this script, then stage_02_track_arrivals.m.
    
%% PARAMETERS TO ADJUST
caseName = 'example'; % Use the same name in stages 01-04. A new name creates a separate case.
velocities = [2000 2400 2100 2400 2000]; % Layer velocities in m/s, top to bottom.
interfaceDepths = [349 812 1224 1950]; % Interface depths at x = 0.
interfaceDips = [0.5 -1.5 3 2.2];
density = 1800;
numberOfExperiments = 3;
centreX = 0;
surfaceHalfWidth = 2500;
surfaceOverlap = 0.80;
focusDepth = 3200;
focusOffsetX = [0 0 0]; % One offset per experiment.
focusOffsetZ = [0 0 0];
numerics = struct('nt',4096, 'nx',1024, 'dt',0.001, 'dx',10, ...
    'fc',60, 'dz',1, 'thetaPass',35, 'thetaStop',45, 'replay',true);
forceRegenerate = false;
makePlots = true;

%% CALCULATIONS: BUILD THE EARTH AND SURVEY
caseFolder = stage_case(caseName);
bundleDirectory = fullfile(caseFolder, 'stage_01');
plotDirectory = fullfile(caseFolder, 'figures');
assert(numberOfExperiments >= 1 && numberOfExperiments == round(numberOfExperiments));
assert(surfaceHalfWidth > 0 && surfaceOverlap >= 0 && surfaceOverlap < 1);
assert(numel(focusOffsetX) == numberOfExperiments && numel(focusOffsetZ) == numberOfExperiments);
earth = struct('velocities',velocities, 'depths',interfaceDepths, ...
    'dips',interfaceDips, 'slopes',tan(interfaceDips*pi/180), 'density',density);
spacing = (1-surfaceOverlap)*2*surfaceHalfWidth;
centres = centreX + ((1:numberOfExperiments)-(numberOfExperiments+1)/2)*spacing;
acquisition = struct('centres',centres, 'surfaceHalfWidth',surfaceHalfWidth, ...
    'nominalSurfaceIntervals',[centres(:)-surfaceHalfWidth centres(:)+surfaceHalfWidth], ...
    'nominalOverlap',surfaceOverlap, ...
    'trueFoci',[centres(:)+focusOffsetX(:), focusDepth+focusOffsetZ(:)]);
domain = [-numerics.nx/2 (numerics.nx/2-1)]*numerics.dx;
assert(min(acquisition.nominalSurfaceIntervals(:)) > domain(1)+600 && ...
    max(acquisition.nominalSurfaceIntervals(:)) < domain(2)-600, ...
    'Survey too wide: increase nx or reduce the aperture/experiment count.');

%% PROPAGATE UPWARD, CHECK REPLAY, AND SAVE EACH EXPERIMENT
% Horizontal layers use exact Fourier propagation; dips use Fourier/RK4.
if makePlots
    plot_generation_subsurface(earth, acquisition, numerics, bundleDirectory);
end
summary = prepare_focusing_bundle(earth, acquisition, numerics, bundleDirectory, ...
    struct('forceRegenerate',forceRegenerate, 'makePlots',makePlots));
dataset = read_focusing_bundle(bundleDirectory);
write_focusing_inputs(bundleDirectory, dataset, centres);
if makePlots
    plot_focusing_stack(dataset, plotDirectory);
end
fprintf('Stage 1 complete. Saved bundle: %s\n', bundleDirectory);

%% LOCAL CALCULATIONS
% Helpers live here so this stage needs no code from earlier folders.

%% ffs atomic write
function ffs_atomic_write(path,value,kind)
% Write a temporary file in the same directory, then install it completely.
% Existing observation files are not replaced by partial writes on interruption.
if nargin<3,kind='mat';end
folder=fileparts(path);if isempty(folder),folder=pwd;end
if ~exist(folder,'dir'),mkdir(folder);end
temporary=[tempname(folder) '.tmp'];cleanup=onCleanup(@()ffs_atomic_write__remove_temporary(temporary)); %#ok<NASGU>
if strcmp(kind,'mat')
 assert(isstruct(value)&&isscalar(value));save(temporary,'-struct','value','-v7');
else
 fid=fopen(temporary,'w','n','UTF-8');assert(fid>=0,'Cannot create temporary text file.');
 try,fprintf(fid,'%s',value);fclose(fid);catch problem,fclose(fid);rethrow(problem);end
end
[ok,message]=movefile(temporary,path,'f');assert(ok,message);
end
function ffs_atomic_write__remove_temporary(path)
if exist(path,'file'),delete(path);end
end

%% ffs check observations
function quality=ffs_check_observations(dataset,maxReplayError)
% Cache admission check, not a claim of physical convergence or valid picks.
if nargin<2,maxReplayError=.02;end
assert(strcmp(dataset.schema,'focusing_fields_v1')&&strcmp(dataset.normalization,'pressure'));
assert(isequal(sort(fieldnames(dataset)),sort({'schema';'runs';'normalization';'timeConvention';'source';'generationChecks'})), ...
 'Keep reference models and true focus metadata outside the observation dataset.');
assert(~isempty(dataset.runs)&&numel(dataset.runs)==numel(dataset.generationChecks));
for run=1:numel(dataset.runs)
 f=dataset.runs{run};
 assert(isequal(sort(fieldnames(f)),sort({'id';'x';'t';'pDown';'pUp'})), ...
  'Observation file contains extra/missing run fields; keep reference geology separate.');
 assert(all(isfinite(f.x))&&all(diff(f.x)>0)&&all(isfinite(f.t))&&all(diff(f.t)>0));
 assert(isequal(size(f.pDown),[numel(f.t) numel(f.x)])&&isequal(size(f.pDown),size(f.pUp)));
 assert(all(isfinite(f.pDown(:)))&&all(isfinite(f.pUp(:))));
 q=dataset.generationChecks{run};
 if ~isfield(q,'focusReplayRelativeError')||~isfinite(q.focusReplayRelativeError)|| ...
    q.focusReplayRelativeError>maxReplayError||q.focusReplayRelativeError<0
  error('ffs:GenerationQuality','Experiment %d has no passing replay check (limit %.3g). Regenerate with replay enabled and the corrected generator.',run,maxReplayError);
 end
 if ~isfinite(q.decompositionRelativeError)||q.decompositionRelativeError>1e-8
  error('ffs:GenerationQuality','Surface decomposition check failed.');
 end
end
quality=struct('passed',true,'maximumReplayError',max(cellfun(@(q)q.focusReplayRelativeError,dataset.generationChecks)), ...
 'replayLimit',maxReplayError,'note','Numerical admission checks only; grid convergence and event-picking checks remain required.');
end

%% ffs export figure
function ffs_export_figure(fig,path)
ffs_style_figure(fig);drawnow;print(fig,path,'-dpng','-r300');
end

%% ffs sha256
function digest=ffs_sha256(value,kind)
% SHA-256 for cache identity/integrity. Uses MATLAB's standard Java runtime.
if nargin<2,kind='text';end
try,engine=javaMethod('getInstance','java.security.MessageDigest','SHA-256');
catch,error('ffs:Hash','This workflow requires MATLAB with its standard Java runtime.');end
if strcmp(kind,'file')
 fid=fopen(value,'rb');assert(fid>=0,'Cannot open file for hashing.');cleanup=onCleanup(@()fclose(fid)); %#ok<NASGU>
 while true
  block=fread(fid,1024*1024,'*uint8');if isempty(block),break;end
  engine.update(typecast(block(:),'int8'));
 end
else
 if ~ischar(value),value=jsonencode(value);end
 block=unicode2native(value,'UTF-8');engine.update(typecast(block(:),'int8'));
end
digest=lower(reshape(dec2hex(typecast(engine.digest(),'uint8'),2).',1,[]));
end

%% ffs style figure
function ffs_style_figure(fig)
% Figure-local style; never modifies the user's root graphics defaults.
set(fig,'Color','w','PaperPositionMode','auto');axes=findall(fig,'Type','axes');
for j=1:numel(axes),set(axes(j),'FontName','Arial','FontSize',10,'LineWidth',.8,'Box','on');end
legends=findall(fig,'Type','legend');for j=1:numel(legends),set(legends(j),'FontSize',9,'AutoUpdate','off','Interpreter','none');end
end

%% generate saved focusing data
function dataset=generate_saved_focusing_data(earth,acquisition,numerics,fileName)
% STEP 2. Actual two-way acoustic fields, not synthetic ray-event impulses.
% Exact omega-kx propagator for horizontal sharp layers. For dipping layers,
% projected Fourier / RK4 Cauchy extrapolation is used (see GUIDE.md).
% No reference velocities, depths, interface count or true focal coordinates
% are exported in dataset. Save earth/acquisition separately for evaluation.
if nargin<4, fileName='focusing_observations.mat'; end
n=struct('nt',4096,'nx',1024,'dt',.001,'dx',10,'fc',60,'dz',1, ...
 'thetaPass',35,'thetaStop',45,'replay',false);
names=fieldnames(numerics);
for j=1:numel(names), assert(isfield(n,names{j})); n.(names{j})=numerics.(names{j}); end
assert(mod(n.nt,2)==0&&mod(n.nx,2)==0&&n.fc*4<1/(2*n.dt));
assert(n.dz>0&&isfinite(n.dz),'Numerical depth step must be positive.');
assert(numel(earth.velocities)==numel(earth.depths)+1&&all(earth.velocities>0));
assert(all(diff([0 earth.depths])>0)&&earth.density>0);
x=(-n.nx/2:n.nx/2-1)*n.dx; t=(-n.nt/2:n.nt/2-1)'*n.dt;
assert(numel(earth.slopes)==numel(earth.depths),'One dip/slope per interface is required.');
interfaceZ=earth.depths(:)+earth.slopes(:)*x;
assert(all(interfaceZ(1,:)>0)&&all(all(diff(interfaceZ,1,1)>0)), ...
 'Interfaces must remain ordered below the surface over the full computational grid.');
kx=2*pi*[0:n.nx/2-1 -n.nx/2:-1]/(n.nx*n.dx);
bins=(2:n.nt/2)'; freq=(bins-1)/(n.nt*n.dt); bins=bins(freq<4*n.fc); freq=freq(freq<4*n.fc);
w=2*pi*freq; rho=earth.density; v=earth.velocities;
pass=double(abs(kx)<w/(1.001*max(v))); pass(:,n.nx/2+1)=0;
wavelet=(1-2*(pi*n.fc*t).^2).*exp(-(pi*n.fc*t).^2);
W=fft(ifftshift(wavelet)); W=W(bins).*generate_saved_focusing_data__taper(freq,3*n.fc,4*n.fc);
kz=cell(1,numel(v));
for j=1:numel(v), kz{j}=sqrt(max(0,(w/v(j)).^2-kx.^2)); end
ang=asin(min(1,abs(kx)*v(end)./w))*180/pi;
delta=zeros(1,n.nx);delta(n.nx/2+1)=1;
base=W.*fft(delta).*generate_saved_focusing_data__taper(ang,n.thetaPass,n.thetaStop).*pass;
foci=acquisition.trueFoci;
assert(size(foci,2)==2&&all(isfinite(foci(:)))&&all(foci(:,2)>0));
assert(all(foci(:,1)>x(1)&foci(:,1)<x(end)),'Focus outside grid.');
assert(all(foci(:,2)>max(interfaceZ(end,:))), ...
 'Every focal plane must lie below the deepest interface across the full grid.');
runs=cell(1,size(foci,1));checks=cell(size(runs));
for run=1:numel(runs)
 fprintf('Generating full-wave experiment %d/%d\n',run,numel(runs));
 P=base.*exp(-1i*kx*foci(run,1));q=-1i*kz{end}.*P/rho;
 PF=P;qF=q;
 if all(abs(earth.slopes)<1e-14)
  propagationMethod='analytical_horizontal';depthSteps=numel(v);
  fprintf('  Analytical upward propagation through %d horizontal layers.\n',numel(v));
  boundaries=[0 earth.depths foci(run,2)];assert(all(diff(boundaries)>0));
  for layer=numel(v):-1:1
   h=boundaries(layer)-boundaries(layer+1);
   [P,q]=generate_saved_focusing_data__propagate(P,q,kz{layer},h,rho,pass);
  end
 else
  propagationMethod='numerical_dipping_RK4';depthSteps=ceil(foci(run,2)/n.dz);
  fprintf('  Numerical upward extrapolation: %d depth steps, dz <= %.3f m.\n',depthSteps,n.dz);
  % Exact discontinuous c(x,z); no tanh smoothing or ray synthesis.
  assert(all(earth.depths+earth.slopes.*x(1)>0)&& ...
         all(earth.depths+earth.slopes.*x(end)>0),'Interface above surface.');
  [P,q]=generate_saved_focusing_data__dipping_propagate(P,q,foci(run,2),0,n.dz,w,kx,x,earth,pass);
 end
 invq=zeros(size(kz{1})); good=pass>0&kz{1}>0;invq(good)=rho./(-1i*kz{1}(good));
 D=.5*(P+invq.*q).*good;U=.5*(P-invq.*q).*good;
 closure=norm(D+U-P,'fro')/max(norm(P,'fro'),eps); assert(closure<1e-10);
 replayError=NaN;
 if n.replay
  if all(abs(earth.slopes)<1e-14)
   PR=P;qR=q;
   for layer=1:numel(v)
    [PR,qR]=generate_saved_focusing_data__propagate(PR,qR,kz{layer},boundaries(layer+1)-boundaries(layer),rho,pass);
   end
  else
   [PR,qR]=generate_saved_focusing_data__dipping_propagate(P,q,0,foci(run,2),n.dz,w,kx,x,earth,pass);
  end
  replayError=norm(PR-PF,'fro')/max(norm(PF,'fro'),eps);
  fprintf('  Cauchy replay pressure relative error: %.4g\n',replayError);
  if replayError>.02
   warning('ffs:Replay','Replay pressure error exceeds 2 percent. Reduce dz and check convergence.');
  end
 end
 runs{run}=struct('id',run,'x',x,'t',t,'pDown',generate_saved_focusing_data__to_time(D,bins,n.nt), ...
  'pUp',generate_saved_focusing_data__to_time(U,bins,n.nt));
 checks{run}=struct('decompositionRelativeError',closure,'focusReplayRelativeError',replayError, ...
  'propagationMethod',propagationMethod,'upwardDepthSteps',depthSteps);
end
% Source wavelet / normalization are processing metadata, not geology.
dataset=struct('schema','focusing_fields_v1','runs',{runs}, ...
 'normalization','pressure','timeConvention','focus emission time is zero; exp(+i omega t)', ...
 'source',struct('wavelet',wavelet,'fc',n.fc,'thetaPass',n.thetaPass,'thetaStop',n.thetaStop), ...
 'generationChecks',{checks});
save(fileName,'dataset','-v7'); % portable MATLAB MAT; no truth in this file
fprintf('Saved focusing wavefields to %s\n',fileName);
end

function [P,q]=generate_saved_focusing_data__propagate(P,q,k,h,rho,pass)
arg=k*h; ss=h*ones(size(k)); ii=abs(arg)>1e-12;ss(ii)=sin(arg(ii))./k(ii);
co=cos(arg);newP=(co.*P+rho*ss.*q).*pass;
q=(-k.^2.*ss.*P/rho+co.*q).*pass;P=newP;
end
function a=generate_saved_focusing_data__to_time(F,bins,nt)
S=zeros(nt,size(F,2));S(bins,:)=ifft(F,[],2);S(nt-bins+2,:)=conj(S(bins,:));
a=fftshift(real(ifft(S,[],1)),1);
end
function a=generate_saved_focusing_data__taper(x,lo,hi)
a=.5*(1+cos(pi*max(0,min(1,(x-lo)/(hi-lo)))));
end
function [P,q]=generate_saved_focusing_data__dipping_propagate(P,q,z0,z1,dz,w,kx,x,e,pass)
direction=sign(z1-z0);steps=ceil(abs(z1-z0)/dz);h=(z1-z0)/steps;
assert(steps>0&&direction~=0);
P=ifft(P,[],2);q=ifft(q,[],2);
for it=1:steps
 z=z0+(it-1)*h;
 [k1P,k1Q]=generate_saved_focusing_data__dipping_rhs(P,q,z,w,kx,x,e,pass);
 [k2P,k2Q]=generate_saved_focusing_data__dipping_rhs(P+h*k1P/2,q+h*k1Q/2,z+h/2,w,kx,x,e,pass);
 [k3P,k3Q]=generate_saved_focusing_data__dipping_rhs(P+h*k2P/2,q+h*k2Q/2,z+h/2,w,kx,x,e,pass);
 [k4P,k4Q]=generate_saved_focusing_data__dipping_rhs(P+h*k3P,q+h*k3Q,z+h,w,kx,x,e,pass);
 P=generate_saved_focusing_data__project_dipping_field(P+h*(k1P+2*k2P+2*k3P+k4P)/6,pass);
 q=generate_saved_focusing_data__project_dipping_field(q+h*(k1Q+2*k2Q+2*k3Q+k4Q)/6,pass);
 if mod(it,200)==0, fprintf('  Cauchy extrapolation z=%.1f m\n',z+h);end
 assert(all(isfinite(P(:)))&&all(isfinite(q(:))),'Unstable extrapolation; reduce dz.');
end
P=fft(P,[],2);q=fft(q,[],2);
end
function output=generate_saved_focusing_data__project_dipping_field(input,pass)
output=ifft(fft(input,[],2).*pass,[],2);
end
function [dP,dq]=generate_saved_focusing_data__dipping_rhs(P0,q0,z,w,kx,x,e,pass)
% Separate local function: no shared workspace with the RK4 stage arrays.
% In the old nested RHS, material c overwrote the parent's RK4 stage c.
velocityRow=e.velocities(1)*ones(size(x));previous=zeros(size(x));
for il=1:numel(e.depths)
 interfaceDepth=e.depths(il)+e.slopes(il)*x;
 assert(all(interfaceDepth>previous),'Crossing interfaces in the forward domain.');previous=interfaceDepth;
 velocityRow(z>=interfaceDepth)=e.velocities(il+1);
end
dP=e.density*q0;
dq=generate_saved_focusing_data__project_dipping_field(-w.^2.*P0./(e.density*velocityRow.^2)+ ...
 ifft(kx.^2.*fft(P0,[],2),[],2)/e.density,pass);
end

%%t each finished experiment immediately: down and up, one below the other
function [figures,info] = plot_saved_focusing_seismograms(dataset,options)
folder = options.outputDirectory;
if ~exist(folder,'dir'), mkdir(folder); end
figures = gobjects(0,1);
info = struct('outputFiles',{{}});
for run = 1:numel(dataset.runs)
    f = dataset.runs{run};
    limit = max([abs(f.pDown(:));abs(f.pUp(:));realmin]);
    fig = figure('Color','w','Name',sprintf('Stage 1 | Experiment %d | Finished signals',f.id), ...
        'NumberTitle','off','Position',[60 45 1100 850]);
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
fig = figure('Color','w','Name','Stage 1 | All focusing functions', ...
    'NumberTitle','off','Position',[65 35 1350 max(650,280*R)]);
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
function plot_generation_subsurface(earth,acquisition,numerics,bundleDirectory)
folder = fullfile(fileparts(bundleDirectory),'figures');
if ~exist(folder,'dir'), mkdir(folder); end
x = linspace(-numerics.nx/2*numerics.dx,(numerics.nx/2-1)*numerics.dx,501);
z = linspace(0,1.12*max(acquisition.trueFoci(:,2)),301).';
model = earth; model.foci = acquisition.trueFoci;
fig = figure('Color','w','Name','Stage 1 | Generation subsurface','NumberTitle','off', ...
    'Position',[45 45 1200 650]);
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

%% prepare focusing bundle
function summary=prepare_focusing_bundle(earth,acquisition,numerics,folder,options)
% Checkpoint one experiment at a time. Reuse only matching, intact, checked data.
% Reference/cache-generation records are never opened by the inverse loader.
if nargin<5,options=struct;end
o=struct('forceRegenerate',false,'makePlots',true);
names=fieldnames(options);for j=1:numel(names),assert(isfield(o,names{j}));o.(names{j})=options.(names{j});end
if ~isfield(numerics,'replay'),numerics.replay=true;end
assert(numerics.replay,'Reusable generated data require the replay check to be enabled.');
if ~exist(folder,'dir'),mkdir(folder);end
privateFolder=folder;waveFolder=folder;
generator=[mfilename('fullpath') '.m'];assert(~isempty(generator));generatorHash=ffs_sha256(generator,'file');
record=struct('earth',earth,'acquisition',acquisition,'numerics',numerics,'generatorSha256',generatorHash);
ffs_atomic_write(fullfile(privateFolder,'generation_record.mat'),struct('generationRecord',record));
N=size(acquisition.trueFoci,1);assert(N>=1&&size(acquisition.trueFoci,2)==2&&all(isfinite(acquisition.trueFoci(:))));
ids=(1:N).';files=cell(N,1);hashes=repmat({'pending'},N,1);statuses=repmat({'pending'},N,1);
for k=1:N,files{k}=sprintf('wavefields_run_%03d.mat',k);end
% An interrupted attempt to change the generation request must not leave an
% old complete public index that appears to certify the new request.
prepare_focusing_bundle__write_index(folder,ids,files,hashes,statuses);
generated=[];reused=[];
for run=1:N
 keyData=struct('schema','generator_cache_v2','earth',orderfields(earth), ...
  'focus',acquisition.trueFoci(run,:),'numerics',orderfields(numerics),'generatorSha256',generatorHash);
 key=ffs_sha256(keyData);path=fullfile(folder,strrep(files{run},'/',filesep));
 recordFile=fullfile(privateFolder,sprintf('cache_run_%03d.mat',run));reuse=false;
 if ~o.forceRegenerate&&exist(path,'file')&&exist(recordFile,'file')
  try
   previous=load(recordFile,'cacheRecord');
   if isfield(previous,'cacheRecord')&&all(isfield(previous.cacheRecord,{'generationKey','wavefieldSha256'}))&& ...
       strcmp(previous.cacheRecord.generationKey,key)&&strcmp(previous.cacheRecord.wavefieldSha256,ffs_sha256(path,'file'))
    saved=load(path,'dataset');ffs_check_observations(saved.dataset);
    assert(numel(saved.dataset.runs)==1&&saved.dataset.runs{1}.id==run,'Cached experiment ID mismatch.');reuse=true;
   end
  catch problem
   fprintf('Cached experiment %d needs regeneration: %s\n',run,problem.message);
  end
 end
 if reuse
  fprintf('Reusing checked focusing experiment %d/%d.\n',run,N);dataset=saved.dataset;reused(end+1)=run; %#ok<AGROW>
 else
  fprintf('Generating/checkpointing experiment %d/%d.\n',run,N);
  oneAcquisition=struct('trueFoci',acquisition.trueFoci(run,:));
  temporary=[tempname(waveFolder) '.mat'];cleanup=onCleanup(@()prepare_focusing_bundle__discard_temporary(temporary)); %#ok<NASGU>
  dataset=generate_saved_focusing_data(earth,oneAcquisition,numerics,temporary);
  assert(strcmp(ffs_sha256(generator,'file'),generatorHash),'Generator changed during calculation. Resume with one consistent version.');
  dataset.runs{1}.id=run;
  % Save rejected fields for inspection, but do not admit them to the inverse.
  ffs_atomic_write(path,struct('dataset',dataset));
  try,quality=ffs_check_observations(dataset);
  catch problem
   statuses{run}='failed';prepare_focusing_bundle__write_index(folder,ids,files,hashes,statuses);rethrow(problem);
  end
  cacheRecord=struct('generationKey',key,'wavefieldSha256',ffs_sha256(path,'file'),'quality',quality);
  ffs_atomic_write(recordFile,struct('cacheRecord',cacheRecord));generated(end+1)=run; %#ok<AGROW>
  clear cleanup
 end
 hashes{run}=ffs_sha256(path,'file');statuses{run}='complete';prepare_focusing_bundle__write_index(folder,ids,files,hashes,statuses);
 if o.makePlots
  plot_saved_focusing_seismograms(dataset,struct('outputDirectory',fullfile(fileparts(folder),'figures')));
 end
end
summary=struct('generated',generated,'reused',reused,'complete',true,'bundleDirectory',folder);
fprintf('Bundle complete: %d generated, %d reused.\n',numel(generated),numel(reused));
end
function prepare_focusing_bundle__write_index(folder,ids,files,hashes,statuses)
text=sprintf('experiment_id\twavefield_file\tsha256\tstatus\n');
for j=1:numel(ids),text=[text sprintf('%d\t%s\t%s\t%s\n',ids(j),files{j},hashes{j},statuses{j})];end %#ok<AGROW>
ffs_atomic_write(fullfile(folder,'wavefield_index.txt'),text,'text');
end
function prepare_focusing_bundle__discard_temporary(path)
if exist(path,'file'),delete(path);end
end

%% read focusing bundle
function [dataset,index]=read_focusing_bundle(folder)
% Read only public observation index and wavefield files. No generation record.
indexFile=fullfile(folder,'wavefield_index.txt');assert(exist(indexFile,'file')==2,'No wavefield_index.txt in this bundle.');
index=readtable(indexFile,'FileType','text','Delimiter','\t');
assert(height(index)>0,'Observation index is empty.');
assert(isequal(index.Properties.VariableNames,{'experiment_id','wavefield_file','sha256','status'}));
assert(isequal(index.experiment_id(:),(1:height(index)).'),'Experiment IDs must be consecutive from 1.');
assert(all(strcmp(index.status,'complete')),'Bundle is incomplete or has failed generation checks. Resume generation before inversion.');
runs=cell(1,height(index));checks=runs;source=[];timeConvention='';
for k=1:height(index)
 relative=index.wavefield_file{k};
 assert(~isempty(regexp(relative,'^wavefields_run_[0-9]+\.mat$','once')),'Invalid wavefield path in index.');
 path=fullfile(folder,strrep(relative,'/',filesep));assert(exist(path,'file')==2,'Indexed wavefield is missing. Resume generation.');
 if ~strcmp(ffs_sha256(path,'file'),index.sha256{k}),error('ffs:Integrity','Wavefield checksum mismatch: %s',relative);end
 input=load(path,'dataset');d=input.dataset;ffs_check_observations(d);
 assert(numel(d.runs)==1&&d.runs{1}.id==k,'One matching experiment per wavefield file is required.');
 if k==1,source=d.source;timeConvention=d.timeConvention;
 else,assert(isequaln(source,d.source)&&strcmp(timeConvention,d.timeConvention),'Inconsistent source/time conventions.');end
 runs{k}=d.runs{1};checks{k}=d.generationChecks{1};
end
dataset=struct('schema','focusing_fields_v1','runs',{runs},'normalization','pressure', ...
 'timeConvention',timeConvention,'source',source,'generationChecks',{checks});
end

%% write focusing inputs
function write_focusing_inputs(folder,dataset,nominalCentres)
% Create EDITABLE observation-side inputs only when absent. Never read truth.
% Later calls preserve all user edits. No actual focus depth is taken from data.
N=numel(dataset.runs);if nargin<3||isempty(nominalCentres)
 nominalCentres=cellfun(@(f)mean([min(f.x) max(f.x)]),dataset.runs);
end
assert(numel(nominalCentres)==N);
inputs=folder;
settings=fullfile(inputs,'inversion_settings.txt');
if ~exist(settings,'file')
 text=sprintf(['# Declared inversion information; units are explicit. Not synthetic truth.\n' ...
 '# Focus depth remains an estimated parameter. 100 m is an assumed 1-sigma prior.\n' ...
 '# A scalar depth/sigma applies to every experiment; comma-separated values may be given per experiment.\n' ...
 '# Use Inf for focus_depth_sigma_m to remove the depth prior; zero is not allowed.\n' ...
 'first_layer_wavespeed_m_s = 2000\nfocus_depth_nominal_m = 2400\nfocus_depth_sigma_m = 100\n' ...
 'n_interfaces = auto\nn_beams = 13\nrank_tolerance = 1e-5\nmax_surface_slowness_s_m = 1.2e-4\n' ...
 'max_interfaces = 4\nmax_iterations = 80\nsigma_time_s = 0.001\nsigma_slowness_s_m = 1e-5\n' ...
 'receiver_association_gate_m = 25\nrefine_fixed_pairs = true\ncheck_jacobian = true\n']);
 ffs_atomic_write(settings,text,'text');
end
positions=fullfile(inputs,'surface_positions.txt');
if ~exist(positions,'file')
 text=sprintf('experiment_id\tposition_id\trole\tx_m\tz_m\n');
 for run=1:N
  x=dataset.runs{run}.x(:).';centre=nominalCentres(run);
  targets=linspace(max(x(1),centre-900),min(x(end),centre+900),13);sourceIds=[];
  for target=targets,[~,id]=min(abs(x-target));sourceIds(end+1)=id;end %#ok<AGROW>
  sourceIds=unique(sourceIds);
  for j=1:numel(sourceIds),text=[text sprintf('%d\t%d\tsource\t%.17g\t0\n',run,j,x(sourceIds(j)))];end %#ok<AGROW>
  % All saved receiver coordinates are available by default. The user can
  % narrow this set; no receiver is invented/relocated during the inverse.
  for j=1:numel(x),text=[text sprintf('%d\t%d\treceiver\t%.17g\t0\n',run,j,x(j))];end %#ok<AGROW>
 end
 ffs_atomic_write(positions,text,'text');
end
end

function folder = stage_case(caseName)
caseName = validate_case_name(caseName);
here = fileparts(mfilename('fullpath'));
leaf = ['results_' caseName];
entries = dir(fullfile(here,'results_*'));
names = {entries.name};
assert(~any(strcmpi(names,leaf) & ~strcmp(names,leaf)), ...
    'Case name differs only by capitalization from an existing case. Use a distinct name or match it exactly.');
folder = fullfile(here,leaf);
end

function name = validate_case_name(name)
if isstring(name) && isscalar(name), name = char(name); end
assert(ischar(name) && isrow(name) && ~isempty(name) && ...
    isempty(regexp(name,'[^a-zA-Z0-9_-]','once')), ...
    'Set caseName using letters, digits, underscores or hyphens.');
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
