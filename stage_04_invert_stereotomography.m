%% STAGE Stage 04: JOINT REFINEMENT OF STAGE Stage 03'S SEQUENTIAL MODEL
% Fixed-evidence refinement. The generation record is used only for plotting.
% Set runMode='check' for a handover check without optimization.
caseName = 'example'; % Use the same name in stages 01-04. A new name creates a separate case.
runMode='invert';                  % 'check' validates handover; 'invert' optimizes.
livePlots=true;                  % Live interface and velocity views during inversion.
minimumThicknessM=5;             % Minimum vertical separation across the full grid.

inputFolder=stage_case(caseName);
outputFolder=fullfile(inputFolder,'stage_04');
plotFolder=fullfile(inputFolder,'figures');
assert(ismember(runMode,{'check','invert'}),'runMode must be check or invert.');
o=joint_options();o.livePlots=livePlots;o.outputFolder=outputFolder;o.plotFolder=plotFolder;
o.minimumThicknessM=minimumThicknessM;
[base,events,geometry,initialModel,manifest]=joint_import(inputFolder);
manifest.inputCase=caseName;manifest.outputCase=caseName;manifest.codeSha256=joint_hash([mfilename('fullpath') '.m']);
initialZ=initialModel.depths(:)+tand(initialModel.dips(:))*base.xBounds;
assert(joint_valid(joint_encode(initialModel),base,o), ...
 'Stage 03 model violates Stage 04 bounds. Minimum interface separation: %.2f m (required %.2f m); shallowest interface: %.2f m.', ...
 min([Inf;reshape(diff(initialZ,1,1),[],1)]),o.minimumThicknessM,min(initialZ(1,:)));
if ~exist(outputFolder,'dir'),mkdir(outputFolder);end
save(fullfile(outputFolder,'input_manifest.mat'),'manifest','o','-v7');
writetable(events,fullfile(outputFolder,'fixed_event_windows.csv'));
joint_write_model(initialModel,fullfile(outputFolder,'initial_model.csv'));
readiness=joint_readiness(base,events,initialModel);writetable(readiness,fullfile(outputFolder,'handover_check.csv'));disp(readiness);
if strcmp(runMode,'check')
 fprintf('Stage 04 handover PASS. No trial propagation or optimization was run.\n');
 fprintf('Input: %s\nOutput: %s\nSet runMode=''invert'' when you choose to run the inversion.\n',inputFolder,outputFolder);
 return;
end

if ~exist(plotFolder,'dir'),mkdir(plotFolder);end
m0=joint_encode(initialModel);m=m0;history=table;bands=unique(min(o.frequencyMaximaHz,min(arrayfun(@(d)max(d.omega)/(2*pi),base.experiments))));
[truth,velocityLimits]=joint_plot_reference(base);
view=joint_live_init(base,initialModel,o,velocityLimits);
for bandIndex=1:numel(bands)
 % Every band uses normalization frozen at the Stage 03 initial model.
 context=joint_context(base,events,geometry,initialModel,bands(bandIndex),base.trainingExperiments,o);
 iterations=o.iterationsPerBand(min(bandIndex,numel(o.iterationsPerBand)));
 [m,fit]=joint_solve(m,m0,context,o,iterations,bandIndex,view);
 if isempty(history),history=fit.history;else,history=[history;fit.history];end %#ok<AGROW>
 writetable(history,fullfile(outputFolder,'joint_history.csv'));
end
[baselineResidual,baselineMetrics]=joint_residual(m0,m0,context,o);
[finalResidual,finalMetrics]=joint_residual(m,m0,context,o);
candidateModel=joint_decode(m,base.knownTopVelocity,base.K);reverted=false;
if sum(finalResidual.^2)>sum(baselineResidual.^2)
 m=m0;finalResidual=baselineResidual;finalMetrics=baselineMetrics;reverted=true;
end
model=joint_decode(m,base.knownTopVelocity,base.K);
J=joint_jacobian(m,m0,context,o);scales=joint_parameter_scales(base.K);
dataJ=J(finalMetrics.dataRows,:).*scales.';
singularValues=svd(dataJ,'econ');rankTolerance=max(1e-10,max([0;singularValues])*1e-6);
modelRank=sum(singularValues>rankTolerance);
% Held-out fields are first evaluated after all fitting and model selection.
heldout=joint_heldout(base,initialModel,model,bands(end),o);
status='joint_iteration_limit';
if reverted,status='reverted_to_stage03_no_training_improvement';elseif fit.converged,status='joint_fixed_evidence_converged';elseif strcmp(fit.stopReason,'no_descent_step'),status='joint_no_descent_step';end
result=struct('schema','stage_joint_fixed_windows_v1','status',status,'initialModel',initialModel, ...
 'model',model,'candidateModel',candidateModel,'m',m,'history',history,'events',events, ...
 'baselineTraining',baselineMetrics,'finalTraining',finalMetrics,'heldout',heldout, ...
 'fixedEvidenceModelRank',modelRank,'modelParameterCount',numel(m),'dataSingularValues',singularValues, ...
 'inputManifest',manifest,'options',o,'interfaceCountCertified',false,'independentUncertaintyEvaluated',false, ...
 'physicsValidated',false,'heldoutUsedForSelection',false,'automaticReassociation',false, ...
 'scope','Fixed Stage 03 event windows and directions; all trial fields start at measured surface spectra. No fresh-pick reassociation, model-order search or focus-sharpness fit.');
save(fullfile(outputFolder,'joint_result.mat'),'result','-v7');
joint_write_model(model,fullfile(outputFolder,'joint_model.csv'));
writetable(heldout,fullfile(outputFolder,'heldout_bottom_residuals.csv'));
writetable(table(singularValues,'VariableNames',{'scaled_data_singular_value'}),fullfile(outputFolder,'model_sensitivity.csv'));
writetable(joint_metric_table(baselineMetrics,finalMetrics),fullfile(outputFolder,'training_objective.csv'));
joint_live_update(view,model,sprintf('%s | fixed-evidence data rank %d / %d',strrep(status,'_',' '),modelRank,numel(m)),o,true);
joint_plot_final_model(result,base,o,truth,velocityLimits);
fprintf('Stage 04: %s. Joint result: %s\n',status,outputFolder);

function o=joint_options()
o=struct('frequencyMaximaHz',[60 120 240],'minimumFrequencyHz',8,'iterationsPerBand',[6 6 8], ...
 'velocityBounds',[1200 3000],'depthBounds',[100 3500],'maximumDipDeg',5, ...
 'localWeight',1,'globalWeight',1,'geometryWeight',.25,'priorWeight',.05,'presenceWeight',1, ...
 'sigmaLocal',.1,'sigmaGlobal',.02,'presenceFraction',.25,'presenceScale',.1, ...
 'spectralAmplitudeFloorRelative',0,'huberDelta',3,'referenceFloorFraction',.01, ...
 'velocityPriorLog',.25,'depthPriorM',150,'dipPriorDeg',1, ...
 'maximumVelocityStepLog',log(1.02),'maximumDepthStepM',3,'maximumDipStepDeg',.05, ...
 'finiteDifferenceLogVelocity',1e-4,'finiteDifferenceDepthM',.05,'finiteDifferenceDipDeg',.002, ...
 'gradientTolerance',1e-5,'stepTolerance',1e-6,'objectiveTolerance',1e-6, ...
 'maximumTrials',8,'livePlots',false,'outputFolder','','plotFolder','');
end

function [base,events,geometry,model,manifest]=joint_import(folder)
paths={fullfile(folder,'stage_03','cancellation_data.mat');fullfile(folder,'stage_03','layer_stripping_result.mat');fullfile(folder,'stage_02','packets.mat')};
for j=1:numel(paths),assert(exist(paths{j},'file')==2,'Missing Stage 03 input: %s',paths{j});end
initialHashes=cellfun(@joint_hash,paths,'UniformOutput',false);
completed=dir(paths{2});checkpoint=dir(fullfile(folder,'stage_03','layer_stripping_checkpoint.mat'));
assert(isempty(checkpoint)||checkpoint.datenum<=completed.datenum+1/86400, ...
 'Stage 03 has a newer checkpoint than its final result; finish that run first.');
A=load(paths{1},'data');S=load(paths{2},'strippingResult');d=A.data;s=S.strippingResult;
assert(strcmp(d.schema,'focusing_boundary_associations_v4'),'Unsupported surface spectrum schema.');
assert(isfield(s,'trainingExperiments')&&isequal(s.trainingExperiments(:),d.trainingExperiments(:)),'Stage 03 split mismatch.');
assert(strcmp(d.measurementSha256,joint_hash(paths{3})),'Stage 2 measurements changed; rerun Stage 03 first.');
model=struct('velocities',double(s.model.velocities(:).'),'depths',double(s.model.depths(:).'),'dips',double(s.model.dips(:).'));
K=numel(model.depths);assert(K>=1&&numel(model.dips)==K&&numel(model.velocities)==K+1,'No complete Stage 03 model.');
assert(abs(model.velocities(1)-d.knownTopVelocity)<1e-10,'Known top velocity mismatch.');
E=numel(d.experiments);train=d.trainingExperiments(:).';
assert(~isempty(train)&&all(ismember(train,1:E))&&numel(unique(train))==numel(train),'Invalid training split.');
for e=1:E
 path=fullfile(folder,d.sources(e).relativePath);assert(strcmp(joint_hash(path),d.sources(e).sha256),'Measured wavefields changed: %s',path);paths{end+1}=path; %#ok<AGROW>
 assert(all(isfinite(d.experiments(e).D0(:)))&&all(isfinite(d.experiments(e).U0(:))),'Nonfinite spectra.');
end
q=s.pairs;required={'interface','experiment_id','source_packet','receiver_packet','hit_x_global_m','interaction_time_s','tangent_p_s_m','cancellation_direction','training'};
assert(all(ismember(required,q.Properties.VariableNames)),'Missing per-layer event provenance.');
q=q(q.interface>=1&q.interface<=K,:);
assert(all(q.training==ismember(q.experiment_id,train)),'Inconsistent event training labels.');
direction=zeros(height(q),1);direction(string(q.cancellation_direction)=="up_below")=1;direction(string(q.cancellation_direction)=="down_below")=2;
events=table((1:height(q)).',double(q.interface),double(q.experiment_id),double(q.source_packet),double(q.receiver_packet), ...
 double(q.hit_x_global_m),double(q.interaction_time_s),double(q.tangent_p_s_m),direction,logical(q.training), ...
 'VariableNames',{'event_id','interface','experiment_id','source_packet','receiver_packet','x_m','time_s','tangential_p_s_m','direction','training'});
events.use_local_fit=events.training&events.direction>0;
assert(all(isfinite(events.x_m)&isfinite(events.time_s)&isfinite(events.tangential_p_s_m)),'Nonfinite localization guides.');
frames=zeros(K,5);
for k=1:K
 path=fullfile(folder,'stage_03',sprintf('stripping_%02d_fresh_packets.csv',k));assert(exist(path,'file')==2,'Missing fresh-packet provenance.');paths{end+1}=path; %#ok<AGROW>
 p=readtable(path);ids=find(events.interface==k);src=events.source_packet(ids);rec=events.receiver_packet(ids);
 assert(all(src>=1&src<=height(p)&rec>=1&rec<=height(p)),'Local packet IDs out of range.');
 assert(all(p.component(src)==1&p.component(rec)==2&p.experiment_id(src)==events.experiment_id(ids)&p.experiment_id(rec)==events.experiment_id(ids)),'Wrong local coordinate frame/packet IDs.');
 if k==1,z=0;dip=0;else,z=model.depths(k-1);dip=model.dips(k-1);end
 frames(k,:)=[k z dip model.velocities(k) height(p)];
 if k==1
  assert(height(p)==height(d.packets)&&max(abs(p.x_m-d.packets.x_m))<1e-8&&max(abs(p.time_s-d.packets.time_s))<1e-8,'First-layer packet IDs do not map to measured surface picks.');
 end
end
base=struct('K',K,'knownTopVelocity',d.knownTopVelocity,'density',d.density,'maxModelSpeed',d.maxModelSpeed, ...
 'experiments',d.experiments,'trainingExperiments',train,'heldOutExperiments',setdiff(1:E,train), ...
 'surfacePackets',d.packets,'xBounds',[min(d.xi) max(d.xi)],'pointCloud',table);
cloud=fullfile(folder,'stage_03','live_plot_points.csv');if exist(cloud,'file'),base.pointCloud=readtable(cloud);paths{end+1}=cloud;end
geometry=joint_geometry_setup(base,events,model);
base.generationRecordPath=fullfile(folder,fileparts(d.sources(1).relativePath),'generation_record.mat');
sha=cellfun(@joint_hash,paths,'UniformOutput',false);
assert(isequal(initialHashes,sha(1:3)),'Stage 03 inputs changed during handover validation.');
manifest=struct('inputFolder',folder,'artifacts',table(paths,sha,'VariableNames',{'path','sha256'}), ...
 'frames',array2table(frames,'VariableNames',{'interface','parent_plane_depth_m','parent_plane_dip_deg','current_layer_speed_m_s','packet_count'}), ...
 'trainingExperiments',train,'heldOutExperiments',base.heldOutExperiments,'stage03Status',s.status, ...
 'measurementPolicy','Deeper packets are localization guides in model-dependent frames, not independent surface measurements. Held-out local labels were selected in Stage 03 and are not used as an independent test.');
end

function T=joint_readiness(base,events,model)
K=base.K;fit=zeros(K,1);guides=fit;
for k=1:K,fit(k)=sum(events.interface==k&events.use_local_fit);guides(k)=sum(events.interface==k);end
assert(all(fit>0),'An inferred interface has no fixed training cancellation evidence.');
T=table((1:K).',model.depths(:),model.dips(:),model.velocities(2:end).',guides,fit, ...
 'VariableNames',{'interface','initial_depth_m','initial_dip_deg','speed_below_m_s','all_localization_guides','fixed_training_windows'});
end

function m=joint_encode(model)
m=[log(model.velocities(2:end)).';model.depths(:)/1000;tand(model.dips(:))/.05];
end
function model=joint_decode(m,c1,K)
model=struct('velocities',[c1;exp(m(1:K))].','depths',m(K+(1:K)).'*1000,'dips',atand(m(2*K+(1:K)).'*.05));
end
function ok=joint_valid(m,base,o)
K=base.K;ok=numel(m)==3*K&&all(isfinite(m));if ~ok,return;end
model=joint_decode(m,base.knownTopVelocity,K);z=model.depths(:)+tand(model.dips(:))*base.xBounds;
ok=all(model.velocities(2:end)>=o.velocityBounds(1)&model.velocities(2:end)<=o.velocityBounds(2))&& ...
 all(model.depths>=o.depthBounds(1)&model.depths<=o.depthBounds(2))&&all(abs(model.dips)<=o.maximumDipDeg)&& ...
 all(z(1,:)>0)&&all(diff(z,1,1)>=o.minimumThicknessM,'all');
end
function s=joint_parameter_scales(K)
s=[repmat(log(1.05),K,1);repmat(.02,K,1);repmat(tand(.25)/.05,K,1)];
end

function g=joint_geometry_setup(base,events,model)
% Only k=1 picks are raw surface observations. Never ray-fit deeper-frame picks as surface data.
ids=find(events.interface==1&events.use_local_fit);g=struct('count',numel(ids),'raw',[],'source',[],'receiver',[],'whitening',[]);
if isempty(ids),return;end
packetIds=unique([events.source_packet(ids);events.receiver_packet(ids)]);P=base.surfacePackets(packetIds,:);M=height(P);
[~,g.source]=ismember(events.source_packet(ids),packetIds);[~,g.receiver]=ismember(events.receiver_packet(ids),packetIds);
g.raw=[P.x_m;P.time_s;P.slowness_s_m];sig=[P.sigma_x_m;P.sigma_time_s;P.sigma_slowness_s_m];
assert(all(isfinite(sig)&sig>0),'Surface geometry covariance is missing.');
h=[repmat(.1,M,1);repmat(1e-5,M,1);repmat(1e-7,M,1)];J=zeros(3*g.count,3*M);
for j=1:3*M,a=g.raw;b=a;a(j)=a(j)+h(j);b(j)=b(j)-h(j);J(:,j)=(joint_geometry(model,g,a)-joint_geometry(model,g,b))/(2*h(j));end
floors=[repmat(5,g.count,1);repmat(.001,g.count,1);repmat(5e-6,g.count,1)];A=J.*sig.';
g.whitening=chol(A*A.'+diag(floors.^2),'lower')\eye(3*g.count);
end
function r=joint_geometry(model,g,raw)
if g.count==0,r=zeros(0,1);return;end
M=numel(raw)/3;x=raw(1:M);t=raw(M+(1:M));p=raw(2*M+(1:M));s=g.source;u=g.receiver;v=model.velocities(1);b=tand(model.dips(1));h=model.depths(1);
qd=sqrt(max(eps,1/v^2-p(s).^2));qu=sqrt(max(eps,1/v^2-p(u).^2));zd=(h+b*x(s))./(1-b*p(s)./qd);zu=(h+b*x(u))./(1+b*p(u)./qu);
r=[x(s)+p(s).*zd./qd-x(u)+p(u).*zu./qu;zd./(v^2*qd)+zu./(v^2*qu)-t(u)+t(s);p(u)-p(s)-b*(qd+qu)];
end

function d=joint_band_data(original,maximumHz,base,o)
rows=find(original.omega>=2*pi*o.minimumFrequencyHz&original.omega<=2*pi*maximumHz);
assert(~isempty(rows),'No measured frequencies in the requested band.');
d=original;d.omega=original.omega(rows);d.D0=original.D0(rows,:);d.U0=original.U0(rows,:);d.density=base.density;d.maxModelSpeed=base.maxModelSpeed;
if isfield(original,'bottomModeIndices')
 [r,c]=ind2sub(size(original.D0),original.bottomModeIndices);map=zeros(size(original.D0,1),1);map(rows)=1:numel(rows);keep=map(r)>0;
 d.modeIndices=unique(sub2ind(size(d.D0),map(r(keep)),c(keep)));
else
 keep=abs(d.k)./d.omega<.8/base.maxModelSpeed;d.modeIndices=find(keep);
end
assert(~isempty(d.modeIndices),'No fixed bottom-field modes in this frequency band.');
d.surfaceReference=sqrt(mean(abs(d.D0(d.modeIndices)).^2+abs(d.U0(d.modeIndices)).^2));
assert(isfinite(d.surfaceReference)&&d.surfaceReference>0,'No measured energy on the fixed modes.');
end

function context=joint_context(base,events,geometry,referenceModel,maximumHz,experimentIds,o)
assert(all(ismember(experimentIds,base.trainingExperiments)),'Held-out experiments must not build fitting context.');
context=struct('base',base,'experimentIds',experimentIds(:).','geometry',geometry,'maximumHz',maximumHz, ...
 'events',events(events.use_local_fit&ismember(events.experiment_id,experimentIds),:),'data',{cell(1,numel(base.experiments))});
N=height(context.events);assert(N>0,'No fixed training cancellation windows.');
[groups,~,group]=unique([context.events.interface context.events.experiment_id],'rows');counts=accumarray(group,1);
context.balance=1./sqrt(size(groups,1)*counts(group));context.componentReference=zeros(N,1);context.totalReference=zeros(N,1);
for e=context.experimentIds
 d=joint_band_data(base.experiments(e),maximumHz,base,o);context.data{e}=d;F=joint_fields(referenceModel,d);
 for j=find(context.events.experiment_id==e).'
  event=context.events(j,:);k=event.interface;
  C=joint_event_window(F.C{k},event,referenceModel,d);U=joint_event_window(F.U{k},event,referenceModel,d);
  total=sqrt(mean(abs(C(:)).^2+abs(U(:)).^2));
  if event.direction==1,component=sqrt(mean(abs(U(:)).^2));else,component=sqrt(mean(abs(C(:)).^2));end
  assert(isfinite(total)&&total>realmin,'Empty initial localization window; inspect Stage 03 provenance.');
  context.totalReference(j)=total;context.componentReference(j)=max(component,o.referenceFloorFraction*total);
 end
end
context.priorScales=[repmat(o.velocityPriorLog,base.K,1);repmat(o.depthPriorM/1000,base.K,1);repmat(tand(o.dipPriorDeg)/.05,base.K,1)];
end

function F=joint_fields(model,d)
K=numel(model.depths);F=struct('C',{cell(1,K)},'U',{cell(1,K)},'Dbelow',{cell(1,K)},'Ubelow',{cell(1,K)});
D=d.D0;U=d.U0;bOld=0;zOld=0;
for k=1:K
 b=tand(model.dips(k));C=joint_rotate(D,model.velocities(k),bOld,zOld,b,model.depths(k),1,d);
 V=joint_rotate(U,model.velocities(k),bOld,zOld,b,model.depths(k),-1,d);
 [D,U]=joint_jump(C,V,model.velocities(k),model.velocities(k+1),d);
 F.C{k}=fftshift(ifft(C,[],2),2);F.U{k}=fftshift(ifft(V,[],2),2);
 F.Dbelow{k}=fftshift(ifft(D,[],2),2);F.Ubelow{k}=fftshift(ifft(U,[],2),2);
 bOld=b;zOld=model.depths(k);
end
F.bottomUp=U;F.bottomDown=D;
end

function values=joint_event_window(spatial,event,model,d)
% Fixed global x, absolute time and reference local slope are localization guides.
% Only the target plane coordinate changes with the candidate dip.
xi=event.x_m*hypot(1,tand(model.dips(event.interface)));
space=[-20 0 20];times=(-ceil(1/d.fc/d.dt):ceil(1/d.fc/d.dt))*d.dt;
query=(xi+space-d.xi(1))/d.dx+1;values=complex(zeros(numel(space),numel(times)));
valid=query>=1&query<=d.nx;if ~any(valid),return;end
left=max(1,min(d.nx-1,floor(query(valid))));fraction=query(valid)-left;
local=spatial(:,left).*(1-fraction)+spatial(:,left+1).*fraction;columns=find(valid);
for j=1:numel(columns)
 col=columns(j);tt=event.time_s+event.tangential_p_s_m*space(col)+times;
 values(col,:)=(2/d.nt)*(local(:,j).'*exp(1i*d.omega*tt));
end
end

function y=joint_robust(x,delta)
% Algebraically equivalent pseudo-Huber residual, stable near zero.
y=x.*sqrt(2./(sqrt(1+(x/delta).^2)+1));
end

function [r,metrics]=joint_residual(m,m0,context,o)
assert(joint_valid(m,context.base,o),'Invalid joint model.');
model=joint_decode(m,context.base.knownTopVelocity,context.base.K);
parts=cell(0,1);isData=cell(0,1);localCost=0;globalCost=0;guardCost=0;
N=height(context.events);ratio=NaN(N,1);presence=ratio;globalRms=NaN(numel(context.experimentIds),1);
for ei=1:numel(context.experimentIds)
 e=context.experimentIds(ei);d=context.data{e};F=joint_fields(model,d);
 for j=find(context.events.experiment_id==e).'
  event=context.events(j,:);k=event.interface;
  C=joint_event_window(F.C{k},event,model,d);U=joint_event_window(F.U{k},event,model,d);
  if event.direction==1,absent=joint_event_window(F.Ubelow{k},event,model,d);else,absent=joint_event_window(F.Dbelow{k},event,model,d);end
  % Direction is imported once. Never take min(up,down) during optimization.
  normalized=absent(:)/(o.sigmaLocal*context.componentReference(j));
  rr=sqrt(o.localWeight)*context.balance(j)/sqrt(numel(absent))*joint_robust([real(normalized);imag(normalized)],o.huberDelta);
  parts{end+1,1}=rr;isData{end+1,1}=true(numel(rr),1);localCost=localCost+sum(rr.^2); %#ok<AGROW>
  ratio(j)=mean(abs(absent(:)).^2)/context.componentReference(j)^2;
  presence(j)=sqrt(mean(abs(C(:)).^2+abs(U(:)).^2))/context.totalReference(j);
  guard=sqrt(o.presenceWeight)*context.balance(j)*max(0,o.presenceFraction-presence(j))/o.presenceScale;
  parts{end+1,1}=guard;isData{end+1,1}=false;guardCost=guardCost+guard^2; %#ok<AGROW>
 end
 u=F.bottomUp(d.modeIndices);globalRms(ei)=sqrt(mean(abs(u).^2))/d.surfaceReference;
 if o.spectralAmplitudeFloorRelative>0
  u=u.*max(0,1-o.spectralAmplitudeFloorRelative*d.surfaceReference./max(abs(u),realmin));
 end
 normalized=u/(o.sigmaGlobal*d.surfaceReference);
 rr=sqrt(o.globalWeight/(numel(context.experimentIds)*numel(u)))*joint_robust([real(normalized(:));imag(normalized(:))],o.huberDelta);
 parts{end+1,1}=rr;isData{end+1,1}=true(numel(rr),1);globalCost=globalCost+sum(rr.^2); %#ok<AGROW>
end
g=context.geometry;
if g.count>0
 normalized=g.whitening*joint_geometry(model,g,g.raw);
 rr=sqrt(o.geometryWeight/numel(normalized))*joint_robust(normalized,o.huberDelta);
else,rr=zeros(0,1);end
geometryCost=sum(rr.^2);parts{end+1,1}=rr;isData{end+1,1}=true(numel(rr),1);
prior=sqrt(o.priorWeight/numel(m))*(m-m0)./context.priorScales;
parts{end+1,1}=prior;isData{end+1,1}=false(numel(prior),1);
r=vertcat(parts{:});dataRows=vertcat(isData{:});
assert(all(isfinite(r)),'Nonfinite joint residual.');
metrics=struct('objective',sum(r.^2),'localCost',localCost,'globalCost',globalCost,'geometryCost',geometryCost, ...
 'presenceCost',guardCost,'priorCost',sum(prior.^2),'windowEnergyRatios',ratio,'minimumPresence',min(presence), ...
 'globalSurfaceNormalizedRms',globalRms,'experimentIds',context.experimentIds,'dataRows',dataRows);
end

function J=joint_jacobian(m,m0,context,o)
f=joint_residual(m,m0,context,o);K=context.base.K;
h=[repmat(o.finiteDifferenceLogVelocity,K,1);repmat(o.finiteDifferenceDepthM/1000,K,1);repmat(tand(o.finiteDifferenceDipDeg)/.05,K,1)];
J=zeros(numel(f),numel(m));
for j=1:numel(m)
 a=m;b=m;a(j)=a(j)+h(j);b(j)=b(j)-h(j);va=joint_valid(a,context.base,o);vb=joint_valid(b,context.base,o);
 if va&&vb,J(:,j)=(joint_residual(a,m0,context,o)-joint_residual(b,m0,context,o))/(2*h(j));
 elseif va,J(:,j)=(joint_residual(a,m0,context,o)-f)/h(j);
 elseif vb,J(:,j)=(f-joint_residual(b,m0,context,o))/h(j);
 else,error('b4:Derivative','No valid perturbation for model parameter %d.',j);end
end
end

function [m,fit]=joint_solve(m,m0,context,o,iterations,band,view)
lambda=1e-2;rows=[];converged=false;reason='iteration_limit';K=context.base.K;
caps=[repmat(o.maximumVelocityStepLog,K,1);repmat(o.maximumDepthStepM/1000,K,1);repmat(tand(o.maximumDipStepDeg)/.05,K,1)];
for it=1:iterations
 [r,metrics]=joint_residual(m,m0,context,o);oldCost=sum(r.^2);J=joint_jacobian(m,m0,context,o);H=J.'*J;g=J.'*r;
 if norm(g,inf)<o.gradientTolerance,converged=true;reason='gradient_tolerance';break;end
 accepted=false;step=zeros(size(m));newCost=oldCost;
 for attempt=1:o.maximumTrials
  step=-(H+lambda*diag(max(diag(H),1)))\g;step=step/max(1,max(abs(step)./caps));trial=m+step;
  if joint_valid(trial,context.base,o)
   rr=joint_residual(trial,m0,context,o);trialCost=sum(rr.^2);
   if trialCost<oldCost-1e-12*max(1,oldCost),m=trial;newCost=trialCost;accepted=true;lambda=max(1e-9,lambda/3);break;end
  end
  lambda=lambda*5;
 end
 rows(end+1,:)=[band context.maximumHz it oldCost newCost norm(step,inf) accepted norm(g,inf)]; %#ok<AGROW>
 model=joint_decode(m,context.base.knownTopVelocity,K);
 joint_live_update(view,model,sprintf('Band %.0f Hz | iteration %d | training objective %.4g',context.maximumHz,it,newCost),o,false);
 if ~isempty(o.outputFolder)
  checkpoint=struct('model',model,'m',m,'band',band,'frequencyMaximumHz',context.maximumHz,'iteration',it,'objective',newCost,'accepted',accepted); %#ok<NASGU>
  save(fullfile(o.outputFolder,'joint_checkpoint.mat'),'checkpoint','-v7');
 end
 fprintf('Stage 04 | band %.0f Hz | iteration %d | %.6g -> %.6g | accepted %d\n',context.maximumHz,it,oldCost,newCost,accepted);
 if ~accepted,reason='no_descent_step';break;end
 if norm(step,inf)<o.stepTolerance&&abs(oldCost-newCost)<o.objectiveTolerance*max(1,oldCost),converged=true;reason='step_and_objective_tolerance';break;end
end
names={'band','maximum_frequency_hz','iteration','objective_before','objective_after','step_infinity_norm','accepted','gradient_infinity_norm'};
if isempty(rows),history=cell2table(cell(0,numel(names)),'VariableNames',names);else,history=array2table(rows,'VariableNames',names);end
fit=struct('converged',converged,'stopReason',reason,'history',history);
end

function T=joint_heldout(base,initial,final,maximumHz,o)
rows=zeros(0,4);
for e=base.heldOutExperiments
 d=joint_band_data(base.experiments(e),maximumHz,base,o);A=joint_fields(initial,d);B=joint_fields(final,d);
 a=sqrt(mean(abs(A.bottomUp(d.modeIndices)).^2))/d.surfaceReference;
 b=sqrt(mean(abs(B.bottomUp(d.modeIndices)).^2))/d.surfaceReference;
 rows(end+1,:)=[e a b b/max(a,realmin)]; %#ok<AGROW>
end
T=array2table(rows,'VariableNames',{'experiment','initial_upgoing_rms_relative_to_surface','final_upgoing_rms_relative_to_surface','final_over_initial'});
end

function T=joint_metric_table(a,b)
terms={'total';'local_cancellation';'bottom_upgoing';'surface_geometry';'presence_guard';'stabilization'};
initial=[a.objective;a.localCost;a.globalCost;a.geometryCost;a.presenceCost;a.priorCost];
final=[b.objective;b.localCost;b.globalCost;b.geometryCost;b.presenceCost;b.priorCost];
T=table(terms,initial,final,'VariableNames',{'term','initial','final'});
end

function joint_write_model(model,path)
T=table((1:numel(model.depths)).',model.depths(:),model.dips(:),model.velocities(1:end-1).',model.velocities(2:end).', ...
 'VariableNames',{'interface','depth_m','dip_deg','speed_above_m_s','speed_below_m_s'});writetable(T,path);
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

function joint_plot_final_model(result,base,o,truth,velocityLimits)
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

fig=figure('Color','w','Name','Stage 04 | Recovered subsurface', ...
 'NumberTitle','off','Position',[80 70 1300 900],'Visible','off');
layout=tiledlayout(fig,2,2,'TileSpacing','compact','Padding','compact');
title(layout,stage_case_title(4,o.plotFolder),'Interpreter','none');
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
if o.livePlots,set(fig,'Visible','on');end
print(fig,fullfile(o.plotFolder,'stage_04_recovered_subsurface.png'),'-dpng','-r300');
savefig(fig,fullfile(o.outputFolder,'stage_04_recovered_subsurface.fig'));
if ~o.livePlots,close(fig);end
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

function view=joint_live_init(base,initial,o,velocityLimits)
view=[];if ~o.livePlots,return;end
fig=findall(groot,'Type','figure','Tag','Stage04_joint_view');
if isempty(fig),fig=figure('Color','w','Name','Stage 04 | Joint refinement','Tag','Stage04_joint_view','NumberTitle','off','Position',[60 50 1250 800]);else,fig=fig(1);clf(fig);end
layout=tiledlayout(fig,1,2,'TileSpacing','compact','Padding','compact');
title(layout,stage_case_title(4,o.plotFolder),'Interpreter','none');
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

function valid=joint_live_valid(view)
valid=~isempty(view)&&isgraphics(view.fig,'figure')&&isgraphics(view.ax,'axes')&& ...
 all(isgraphics(view.lines,'line'))&&all(isgraphics(view.layers,'patch'));
end

function joint_live_update(view,model,message,o,final)
if ~joint_live_valid(view),return;end
joint_live_draw(view,model,message);drawnow;
% Figure callbacks can close the window or clear its axes during drawnow.
if isempty(o.plotFolder)||~joint_live_valid(view),return;end
if ~exist(o.plotFolder,'dir'),mkdir(o.plotFolder);end
try
 print(view.fig,fullfile(o.plotFolder,'stage_04_joint_live.png'),'-dpng','-r300');
 if final&&joint_live_valid(view)
  savefig(view.fig,fullfile(o.outputFolder,'stage_04_joint_live.fig'));
 end
catch problem
 if joint_live_valid(view)
  rethrow(problem);
 end
end
end

function digest=joint_hash(path)
engine=javaMethod('getInstance','java.security.MessageDigest','SHA-256');fid=fopen(path,'rb');assert(fid>=0,'Cannot hash %s',path);cleanup=onCleanup(@()fclose(fid)); %#ok<NASGU>
while true,block=fread(fid,1024*1024,'*uint8');if isempty(block),break;end;engine.update(typecast(block(:),'int8'));end
digest=lower(reshape(dec2hex(typecast(engine.digest(),'uint8'),2).',1,[]));
end
function output=joint_rotate(F,c,bOld,zOld,bNew,zNew,direction,data)
% Rotation between planar depth levels. Tangential spectrum includes dk/dkt.
tOld=[1 bOld]/hypot(1,bOld);nOld=[-bOld 1]/hypot(1,bOld);
tNew=[1 bNew]/hypot(1,bNew);nNew=[-bNew 1]/hypot(1,bNew);
k=data.k;output=zeros(size(F));
if abs(bOld-bNew)<1e-14
 q=sqrt(max(0,(data.omega/c).^2-k.^2));
 Kz=k*tOld(2)-direction*q*nOld(2);output=F.*exp(1i*Kz*(zNew-zOld));
else
for j=1:numel(data.omega)
 w=data.omega(j);rad=(w/c)^2-k.^2;valid=rad>1e-12;
 q=sqrt(max(rad,0));safe=max(q,1e-8);
 Kx=k*tOld(1)-direction*q*nOld(1);Kz=k*tOld(2)-direction*q*nOld(2);
 mapped=Kx*tNew(1)+Kz*tNew(2);
 jac=tOld*tNew.'+direction*(k./safe)*(nOld*tNew.');
 valid=valid&jac>1e-6&(-direction*(Kx*nNew(1)+Kz*nNew(2))>0);
 if sum(valid)<4,continue;end
 [nodes,order]=sort(mapped(valid));values=F(j,valid).*exp(1i*Kz(valid)*(zNew-zOld))./jac(valid);
 output(j,:)=interp1(nodes,values(order),k,'pchip',0);
end
end
% Fixed support for all candidates avoids reducing the loss by deleting modes.
p=abs(k)./data.omega;pmax=1/data.maxModelSpeed;
mask=.5*(1+cos(pi*max(0,min(1,(p-.85*pmax)/(.13*pmax)))));
output=output.*mask;
end
function [D2,U2,t12,r21]=joint_jump(D1,U1,c1,c2,data)
p=data.k./data.omega;q1=sqrt(max(0,1/c1^2-p.^2));q2=sqrt(max(0,1/c2^2-p.^2));
Y1=q1/data.density;Y2=q2/data.density;good=Y1>0&Y2>0;a=zeros(size(p));b=a;t12=a;r21=a;
a(good)=.5*(1+Y1(good)./Y2(good));b(good)=.5*(1-Y1(good)./Y2(good));
t12(good)=2*Y1(good)./(Y1(good)+Y2(good));r21(good)=(Y2(good)-Y1(good))./(Y1(good)+Y2(good));
D2=a.*D1+b.*U1;U2=b.*D1+a.*U1;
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
