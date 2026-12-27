% Dipping workflow: geometry -> phase/cancellation -> stripping -> fresh picks.
% The old surface-window output is retained only as a comparison/legacy input.
% Live views of pair-derived points, retained interfaces and layer velocities.
% Main results: stripping_interface_constraints.csv and layer_stripping_result.mat.
%% STAGE 3: CANDIDATE RELATIONSHIPS AND MULTI-EXPERIMENT SPECTRA
% Apparent depth is a homogeneous-top-speed proposal, never certified geology.
caseName = 'steeper_dips_4interface'; % Use the same name in stages 01-04. A new name creates a separate case.
associationGeometry='model_conditioned'; % Or 'horizontal_control'; never inferred from synthetic truth.
minimumWaveformCorrelation=.7;
spatialStride=2; maximumModelSpeed=3200;
apparentDepthBounds=[150 3500]; depthBinWidth=40; minimumSeedSeparation=120;
relationshipMinimumLocations=3;relationshipMinimumSpan=240; % metres
lastBoundaryMinimumLocations=2; % Sparse last windows still need distinct picks on both tracks.
relationshipDepthTolerance=60;relationshipRelativeTolerance=.08;
maximumInterfaceHypotheses=5; % Maximum initial depth proposals for the first interface.
maximumInterfaces=10; % Maximum number of interfaces during layer stripping.
maximumPairsPerInterface=12;
makePlots=true;
holdOutLastExperiment=true;
folder=stage_case(caseName);
measuredFile=fullfile(folder,'stage_02','packets.mat');input=load(measuredFile);
plotFolder=fullfile(folder,'figures');if ~exist(plotFolder,'dir'),mkdir(plotFolder);end
packets=input.packets;metadata=input.metadata;v=metadata.knownTopVelocity;
liveFigure=[];
if makePlots,liveFigure=pair_live_init(packets.x_m,apparentDepthBounds(2),v,plotFolder);end
assert(strcmp(metadata.schema,'focusing_event_windows_v4')&&isfield(input,'packetWindows')&& ...
 all(ismember({'track_id','track_confidence','track_ambiguous','event_window_role','boundary_window_ambiguous'},packets.Properties.VariableNames)), ...
 'Run the revised Stage 2 first: supported track information is required.');
trainingExperiments=1:numel(metadata.sources);
if holdOutLastExperiment&&numel(metadata.sources)>=3,trainingExperiments=1:numel(metadata.sources)-1;end
rows=zeros(0,8);
for e=unique(packets.experiment_id).'
 downs=find(packets.experiment_id==e&packets.component==1);ups=find(packets.experiment_id==e&packets.component==2);
 for s=downs.'
  T=packets.time_s(ups)-packets.time_s(s);ps=-packets.slowness_s_m(s);pr=packets.slowness_s_m(ups);
  cs=sqrt(max(1e-6,1-(v*ps)^2));cr=sqrt(max(1e-6,1-(v*pr).^2));
  z=T*v./(1/cs+1./cr);xs=packets.x_m(s)-v*ps*z/cs;xr=packets.x_m(ups)-v*pr.*z./cr;
  closure=abs(xs-xr);x=(xs+xr)/2;
  % Homogeneous closure is an anchor test, not a veto on deeper proposals.
  use=find(z>apparentDepthBounds(1)&z<apparentDepthBounds(2)&isfinite(z)& ...
   abs(v*ps)<1&abs(v*pr)<1);
  for j=use.'
   amplitude=sqrt(hypot(packets.amplitude_real(s),packets.amplitude_imag(s))*hypot(packets.amplitude_real(ups(j)),packets.amplitude_imag(ups(j))));
   rows(end+1,:)=[s ups(j) e z(j) x(j) closure(j) amplitude 0]; %#ok<AGROW>
  end
 end
end
assert(~isempty(rows),'No candidate relationships. Inspect stage 2 and proposal bounds; no model inferred.');
candidates=array2table(rows,'VariableNames',{'source_packet','receiver_packet','experiment_id', ...
 'apparent_depth_m','apparent_x_m','closure_m','amplitude','seed_id'});
candidates.source_track_id=packets.track_id(candidates.source_packet);
candidates.receiver_track_id=packets.track_id(candidates.receiver_packet);
candidates.track_confidence=sqrt(packets.track_confidence(candidates.source_packet).*packets.track_confidence(candidates.receiver_packet));
candidates.track_ambiguous=packets.track_ambiguous(candidates.source_packet)|packets.track_ambiguous(candidates.receiver_packet);
% Track confidence is a heuristic support weight, not a probability.
candidates.track_confidence(candidates.track_ambiguous)=.5*candidates.track_confidence(candidates.track_ambiguous);
% Pairing is assessed across entire track relationships before depth voting.
relationshipOptions=struct('minimumLocations',relationshipMinimumLocations,'minimumSpan',relationshipMinimumSpan, ...
 'depthTolerance',relationshipDepthTolerance,'relativeTolerance',relationshipRelativeTolerance,'maximumApparentDip',10);
anchorGeometry=candidates.closure_m<160& ...
 abs(-packets.slowness_s_m(candidates.source_packet)+packets.slowness_s_m(candidates.receiver_packet))<1.5e-4;
provisional=candidates(~anchorGeometry,:);
[rawCandidates,relationships]=cf_track_relationships(candidates(anchorGeometry,:),packets,relationshipOptions);
[rawCandidates,boundaryPolicy]=cf_boundary_associations(rawCandidates,packets,input.packetWindows,input.windowOffsets, ...
 associationGeometry,minimumWaveformCorrelation,v,relationshipMinimumLocations,relationshipMinimumSpan,lastBoundaryMinimumLocations);
boundaryPolicy.minimumAmplitude=metadata.componentSelection.minimumRelativeAmplitude;
boundaryPolicy.boundaryWindowCycles=metadata.boundaryWindowCycles;
boundaryPolicy.noiseMultiplier=metadata.lastComponentSettings.noiseMultiplier;
candidates=rawCandidates(rawCandidates.boundary_eligible,:);
% Failed surface-family support is not a physical veto on a dipping pair.
% Keep every non-anchor hypothesis for later refracted-ray/model validation.
% This does not allow rejected relationships to vote as certified boundaries.
deferredCandidates=rawCandidates(~rawCandidates.boundary_eligible,:);
weak=~deferredCandidates.relationship_accepted;
deferredCandidates.track_confidence(weak)=.1*deferredCandidates.track_confidence(weak);
deferredCandidates.relationship_consistency(weak)=max(.1,deferredCandidates.relationship_consistency(weak));
if ~isempty(provisional)
 [provisional,provisionalRelationships]=cf_track_relationships(provisional,packets,relationshipOptions);
 offset=max([0;rawCandidates.relationship_id]);
 provisional.relationship_id=provisional.relationship_id+offset;
 provisionalRelationships.relationship_id=provisionalRelationships.relationship_id+offset;
 [provisional,~]=cf_boundary_associations(provisional,packets,input.packetWindows,input.windowOffsets, ...
  associationGeometry,minimumWaveformCorrelation,v,relationshipMinimumLocations,relationshipMinimumSpan,lastBoundaryMinimumLocations);
 provisional.boundary_eligible(:)=false;provisional.boundary_kind(:)=0;
 provisional.association_reason(:)="provisional_deeper_geometry_requires_model_validation";
 % Keep uncertain deeper evidence at a low, nonzero proposal weight.
 provisional.track_confidence=.1*provisional.track_confidence./(1+(provisional.closure_m/160).^2);
 provisional.relationship_consistency=max(.1,provisional.relationship_consistency);
 deferredCandidates=[deferredCandidates;provisional];
 rawCandidates=[rawCandidates;provisional];relationships=[relationships;provisionalRelationships];
end
output=fullfile(folder,'stage_03');if ~exist(output,'dir'),mkdir(output);end
writetable(rawCandidates,fullfile(output,'all_candidate_pairs.csv'));
writetable(relationships,fullfile(output,'track_relationship_diagnostics.csv'));
writetable(deferredCandidates,fullfile(output,'deferred_associations.csv'));
% Expose every waveform-matched boundary hypothesis, including sparse families.
% These are diagnostic hypotheses, not additional primary/cancellation picks.
boundaryHypotheses=rawCandidates(rawCandidates.boundary_kind>0 & ...
 abs(rawCandidates.waveform_correlation_signed)>=minimumWaveformCorrelation,:);
writetable(boundaryHypotheses,fullfile(output,'all_boundary_hypotheses.csv'));
assert(height(candidates)+height(deferredCandidates)==height(rawCandidates), ...
 'Every candidate must be retained as an anchor or a deferred hypothesis.');
% Empty legacy boundary catalogues must not block geometry-first stripping.
if isempty(candidates),fprintf('No legacy surface boundary pairs; continuing with measured geometry.\n');end
% Geometric consistency is a heuristic weight, not a certified ray history.
candidates.track_confidence=candidates.track_confidence.*candidates.relationship_consistency;
deferredCandidates.track_confidence=deferredCandidates.track_confidence.*deferredCandidates.relationship_consistency;
% One continuity-weighted vote per depth-bin / midpoint-cell / experiment.
edges=apparentDepthBounds(1):depthBinWidth:apparentDepthBounds(2);centres=(edges(1:end-1)+edges(2:end))/2;
bin=discretize(candidates.apparent_depth_m,edges);valid=isfinite(bin)&ismember(candidates.experiment_id,trainingExperiments);
[votes,~,group]=unique([bin(valid),round(candidates.apparent_x_m(valid)/240),candidates.experiment_id(valid)],'rows');
weights=accumarray(group,candidates.track_confidence(valid),[],@max);
support=accumarray(votes(:,1),weights,[numel(centres),1]);smooth=conv(support,[1 2 3 2 1]/9,'same');
peaks=find(smooth>=[-Inf;smooth(1:end-1)]&smooth>[smooth(2:end);-Inf]&smooth>=2);
[~,order]=sort(smooth(peaks),'descend');selected=[];
for id=peaks(order).'
 if isempty(selected)||all(abs(centres(id)-centres(selected))>=minimumSeedSeparation),selected(end+1)=id;end %#ok<AGROW>
 if numel(selected)>=maximumInterfaceHypotheses,break;end
end
if isempty(selected),fprintf('Legacy surface seeds unresolved; sequential inference does not use them.\n');end
seedDepths=centres(selected).';seedSupport=smooth(selected); % Ranked by support, NOT by true interface index.
if ~isempty(seedDepths)
 for j=1:height(candidates),[~,candidates.seed_id(j)]=min(abs(seedDepths-candidates.apparent_depth_m(j)));end
end
experiments=struct([]);
for e=1:numel(metadata.sources)
 path=fullfile(folder,metadata.sources(e).relativePath);
 assert(strcmp(cf_hash(path),metadata.sources(e).sha256),'Wavefields changed: rerun stage 2.');
 input=load(path,'dataset');f=input.dataset.runs{1};nt=numel(f.t);nx=numel(f.x);dx=mean(diff(f.x))*spatialStride;
 assert(mod(nx,2*spatialStride)==0,'Stride must divide the spatial FFT grid.');
 kOriginal=2*pi*[0:nx/2-1 -nx/2:-1]/(nx*mean(diff(f.x)));cutoff=pi/dx;
 fraction=max(0,min(1,(abs(kOriginal)-.75*cutoff)/(.2*cutoff)));antiAlias=.5*(1+cos(pi*fraction));
 D=cf_spectrum(f.pDown,antiAlias,spatialStride);U=cf_spectrum(f.pUp,antiAlias,spatialStride);
 bins=(2:nt/2).';freq=(bins-1)/(nt*mean(diff(f.t)));take=freq<4*input.dataset.source.fc;bins=bins(take);freq=freq(take);
 experiments(e).D0=D(bins,:);experiments(e).U0=U(bins,:);experiments(e).omega=2*pi*freq; %#ok<SAGROW>
 experiments(e).nt=nt;experiments(e).dt=mean(diff(f.t));experiments(e).fc=input.dataset.source.fc;experiments(e).dx=dx;experiments(e).nx=size(D,2);
 experiments(e).xi=f.x(1:spatialStride:end);experiments(e).k=2*pi*[0:size(D,2)/2-1 -size(D,2)/2:-1]/(size(D,2)*dx);
 modeIds=[];
 for row=unique(round(linspace(max(1,round(10/(freq(2)-freq(1)))),numel(freq),24)))
  cols=find(abs(experiments(e).k)<.8*experiments(e).omega(row)/maximumModelSpeed);
  if isempty(cols),continue;end
  [~,ordering]=sort(experiments(e).k(cols));cols=cols(ordering);cols=cols(unique(round(linspace(1,numel(cols),24))));
  modeIds=[modeIds;sub2ind(size(experiments(e).D0),repmat(row,numel(cols),1),cols(:))]; %#ok<AGROW>
 end
 experiments(e).bottomModeIndices=modeIds;
 experiments(e).identifier=metadata.sources(e).sha256;experiments(e).relativePath=metadata.sources(e).relativePath;
end
data=struct('schema','focusing_boundary_associations_v4','packets',packets,'candidates',candidates,'deferredCandidates',deferredCandidates,'boundaryPolicy',boundaryPolicy, ...
 'seedDepths',seedDepths,'seedSupport',seedSupport,'relationships',relationships,'relationshipOptions',relationshipOptions,'maximumPairsPerInterface',maximumPairsPerInterface, ...
 'knownTopVelocity',v,'density',metadata.density,'maxModelSpeed',maximumModelSpeed, ...
 'measurementSha256',cf_hash(measuredFile),'identifier',cf_hash(measuredFile),'experiments',experiments, ...
 'sources',metadata.sources,'trainingExperiments',trainingExperiments,'scope','Surface first/last windows initialize only the uppermost interface. Intermediate and dipping/deeper associations require model-conditioned redatuming.');
data.anchorSeedId=0;data.anchorDepth=NaN;
if ~isempty(seedDepths),data.anchorSeedId=1;data.anchorDepth=seedDepths(1);end
data.proposalPolicy='Surface boundary seeds anchor the uppermost interface; deferred geometry is initialization evidence only, not a certified deeper reflector.';
% Common grid is required for noncrossing-interface bounds; spectra can differ in time.
for e=2:numel(experiments),assert(isequal(experiments(e).xi,experiments(1).xi),'Experiments must share a spatial grid.');end
data.xi=experiments(1).xi;data.dx=experiments(1).dx;data.nx=experiments(1).nx;
save(fullfile(output,'cancellation_data.mat'),'data','-v7');writetable(candidates,fullfile(output,'candidate_pairs.csv'));
writetable(table(seedDepths,seedSupport),fullfile(output,'depth_proposals.csv'));
% Legacy surface diagnostics are saved as tables; no additional figures.
fprintf('Stage 3: %d first/last boundary pairs; %d deferred model-dependent pairs; %d uppermost-interface seed(s). Total interface count remains unknown.\n',height(candidates),height(deferredCandidates),numel(seedDepths));

%% Dipping experiment: geometry first, cancellation second, fresh picks per layer.
% No generation record, reference depths, true dips or interface count is read.
stripSettings=struct('maximumInterfaces',maximumInterfaces,'minimumThickness',80,'maximumStep',2200, ...
 'maximumDepth',3500,'maximumDip',5,'minimumPairs',6,'minimumSpan',480, ...
 'minimumExperiments',min(2,numel(trainingExperiments)),'correlation',.7, ...
 'maximumCancellationRatio',.3,'minimumContrast',.025,'makePlots',makePlots);
strippingResult=pair_strip(data,metadata,folder,stripSettings,liveFigure);
save(fullfile(output,'layer_stripping_result.mat'),'strippingResult','stripSettings','-v7');
if makePlots
 generationRecordPath=fullfile(folder,fileparts(data.sources(1).relativePath),'generation_record.mat');
 velocityLimits=[1200 3000];
 if isfile(generationRecordPath)
  reference=load(generationRecordPath,'generationRecord');
  velocities=reference.generationRecord.earth.velocities;
  velocityLimits=[min(velocities)-100 max(velocities)+100];
 end
 pair_plot_recovered_model(strippingResult.model,data.xi,plotFolder,output,velocityLimits);
 pair_plot_fitted_rays(strippingResult,data.xi,plotFolder,output);
end

function pair_plot_fitted_rays(result,xi,plotFolder,output)
model=result.model;K=numel(model.depths);
if K==0,return;end
x=[min(xi) max(xi)];
interfaces=model.depths(:)+tand(model.dips(:))*x;
fig=figure('Color','w','Name','Stage 03 | Fitted ray pairs', ...
 'NumberTitle','off','Position',[90 80 1200 740]);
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
print(fig,fullfile(plotFolder,'stage_03_fitted_rays.png'),'-dpng','-r300');
savefig(fig,fullfile(output,'stage_03_fitted_rays.fig'));
end

function pair_plot_recovered_model(model,xi,plotFolder,output,velocityLimits)
x=[min(xi) max(xi)];
interfaces=model.depths(:)+tand(model.dips(:))*x;
bottom=max([0;interfaces(:)])+400;
edges=[0 0;interfaces;bottom bottom];
fig=figure('Color','w','Name','Stage 03 | Recovered subsurface', ...
 'NumberTitle','off','Position',[80 70 1050 620]);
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
print(fig,fullfile(plotFolder,'stage_03_recovered_subsurface.png'),'-dpng','-r300');
savefig(fig,fullfile(output,'stage_03_recovered_subsurface.fig'));
end

function [c,summary]=cf_track_relationships(c,packets,o)
% A family is one experiment and one Down-track / Up-track combination.
[keys,~,family]=unique([c.experiment_id c.source_track_id c.receiver_track_id],'rows');
c.relationship_id=family;c.relationship_accepted=false(height(c),1);
c.relationship_residual_m=NaN(height(c),1);c.relationship_consistency=zeros(height(c),1);
c.relationship_reason=repmat("insufficient_repeated_geometry",height(c),1);
rows=zeros(size(keys,1),11);reasons=strings(size(keys,1),1);
for g=1:size(keys,1)
 ids=find(family==g);q=c(ids,:);x=q.apparent_x_m;z=q.apparent_depth_m;
 tolerance=max(o.depthTolerance,o.relativeTolerance*median(z));
 A=[ones(numel(x),1),(x-median(x))/1000];weights=max(q.track_confidence,.05);
 b=pinv(A.*sqrt(weights))*(z.*sqrt(weights));
 for iteration=1:4
  residual=z-A*b;robust=min(1,tolerance./max(abs(residual),eps));w=weights.*robust;
  b=pinv(A.*sqrt(w))*(z.*sqrt(w));
 end
 residual=z-A*b;c.relationship_residual_m(ids)=residual;
 eligible=find(abs(residual)<=tolerance);cost=q.closure_m(eligible)/160+abs(residual(eligible))/tolerance;
 [~,order]=sort(cost);chosen=[];usedSource=[];usedReceiver=[];
 % An observation cannot create apparent support by being paired repeatedly.
 for a=eligible(order).'
  if ismember(q.source_packet(a),usedSource)||ismember(q.receiver_packet(a),usedReceiver),continue;end
  chosen(end+1)=a;usedSource(end+1)=q.source_packet(a);usedReceiver(end+1)=q.receiver_packet(a); %#ok<AGROW>
 end
 sx=packets.x_m(usedSource);rx=packets.x_m(usedReceiver);
 sourceSpan=0;receiverSpan=0;if ~isempty(chosen),sourceSpan=max(sx)-min(sx);receiverSpan=max(rx)-min(rx);end
 nSource=numel(unique(sx));nReceiver=numel(unique(rx));dip=atand(b(2)/1000);
 rms=Inf;if ~isempty(chosen),rms=sqrt(mean(residual(chosen).^2));end
 accepted=numel(chosen)>=o.minimumLocations&&nSource>=o.minimumLocations&&nReceiver>=o.minimumLocations ...
  &&sourceSpan>=o.minimumSpan&&receiverSpan>=o.minimumSpan&&abs(dip)<=o.maximumApparentDip&&rms<=tolerance;
 reason="insufficient_repeated_geometry";
 if abs(dip)>o.maximumApparentDip,reason="inconsistent_apparent_geometry";
 elseif accepted,reason="supported_competing_relationship";end
 c.relationship_reason(ids)=reason;
 if accepted
  c.relationship_reason(ids)="outlier_or_reused_measurement";
  keep=ids(chosen);c.relationship_accepted(keep)=true;c.relationship_reason(keep)=reason;
  c.relationship_consistency(keep)=1./(1+(residual(chosen)/tolerance).^2);
 end
 rows(g,:)=[g keys(g,:) numel(ids) numel(chosen) sourceSpan receiverSpan b(1)-b(2)*median(x)/1000 dip rms];
 reasons(g)=reason;
end
summary=array2table(rows,'VariableNames',{'relationship_id','experiment','down_track','up_track', ...
 'raw_pairs','independent_pairs','source_span_m','receiver_span_m','apparent_intercept_m','apparent_dip_deg','depth_rms_m'});
summary.accepted=reasons=="supported_competing_relationship";summary.reason=reasons;
end

function [c,policy]=cf_boundary_associations(c,packets,windows,offsets,geometry,minCorrelation,v,minLocations,minSpan,lastMinLocations)
assert(ismember(geometry,{'horizontal_control','model_conditioned'}),'Unknown association geometry.');
n=height(c);c.boundary_kind=zeros(n,1);c.boundary_eligible=false(n,1);c.common_p_compatible=false(n,1);
c.waveform_correlation_signed=NaN(n,1);c.waveform_lag_s=NaN(n,1);c.requires_model_validation=true(n,1);
c.association_reason=repmat("intermediate_or_unresolved_window",n,1);
for j=1:n
 s=c.source_packet(j);r=c.receiver_packet(j);down=string(packets.event_window_role(s));up=string(packets.event_window_role(r));
 if down=="first"&&up=="first",kind=1;elseif down=="last"&&up=="last",kind=2;else,continue;end
 if packets.boundary_window_ambiguous(s)||packets.boundary_window_ambiguous(r)
  c.association_reason(j)="ambiguous_boundary_window";continue;
 end
 [correlation,lag]=cf_waveform_match(windows{s},offsets{s},windows{r},offsets{r});
 c.waveform_correlation_signed(j)=correlation;c.waveform_lag_s(j)=lag;
 if abs(correlation)<minCorrelation,c.association_reason(j)="boundary_waveform_mismatch";continue;end
 pD=packets.slowness_s_m(s);pU=packets.slowness_s_m(r);
 sameP=abs(pD-pU)<=max(2e-5,3*hypot(packets.sigma_slowness_s_m(s),packets.sigma_slowness_s_m(r)));
 c.common_p_compatible(j)=sameP;
 if strcmp(geometry,'horizontal_control')
  if ~sameP,c.association_reason(j)="horizontal_ray_parameter_mismatch";continue;end
  p=(pD+pU)/2;q=sqrt(max(0,1/v^2-p^2));
  lagTau=(packets.time_s(r)-p*packets.x_m(r))-(packets.time_s(s)-p*packets.x_m(s));
  if q<=0||lagTau<=0,c.association_reason(j)="invalid_horizontal_boundary_lag";continue;end
  c.apparent_depth_m(j)=lagTau/(2*q); % Radon lag, not a full ray-path time.
 end
 c.boundary_kind(j)=kind;c.boundary_eligible(j)=c.relationship_accepted(j);
 c.association_reason(j)="surface_boundary_hypothesis_requires_model_validation";
end
% A boundary label on one isolated pair is not enough for a seed vote.
for family=unique(c.relationship_id(c.boundary_eligible)).'
 for kind=1:2
  requiredLocations=minLocations;if kind==2,requiredLocations=lastMinLocations;end
  ids=find(c.relationship_id==family&c.boundary_kind==kind&c.boundary_eligible);
  if isempty(ids),continue;end
  sx=packets.x_m(c.source_packet(ids));rx=packets.x_m(c.receiver_packet(ids));
  if numel(unique(sx))<requiredLocations||numel(unique(rx))<requiredLocations||max(sx)-min(sx)<minSpan||max(rx)-min(rx)<minSpan
   c.boundary_eligible(ids)=false;c.association_reason(ids)="insufficient_boundary_window_support";
  end
 end
end
policy=struct('geometry',geometry,'minimumWaveformCorrelation',minCorrelation, ...
 'minimumBoundaryLocations',[minLocations lastMinLocations],'minimumBoundarySpan',minSpan, ...
 'uppermostInterfaceOnly',true,'requiresModelValidation',true, ...
 'rule','First-first or last-last resolved windows, signed waveform consistency and multi-position support. No intermediate pair votes for a surface reflector.', ...
 'boundaryWindowCycles',.75,'minimumAmplitude',[1e-3 5e-3],'noiseMultiplier',6);
end
function [correlation,lag]=cf_waveform_match(a,ta,b,tb)
a=a(:);ta=ta(:);b=interp1(tb(:),b(:),ta,'linear',0);dt=median(diff(ta));
maximumLag=max(1,floor(.08*(ta(end)-ta(1))/dt));correlation=0;lag=0;
for shift=-maximumLag:maximumLag
 if shift>=0,aa=a(1:end-shift);bb=b(1+shift:end);else,aa=a(1-shift:end);bb=b(1:end+shift);end
 value=real(aa'*bb)/max(sqrt(sum(abs(aa).^2)*sum(abs(bb).^2)),realmin);
 if abs(value)>abs(correlation),correlation=value;lag=shift*dt;end
end
end

function F=cf_spectrum(P,antiAlias,stride)
P=fftshift(real(ifft(fft(ifftshift(P,2),[],2).*antiAlias,[],2)),2);
P=P(:,1:stride:end);F=fft(fft(ifftshift(ifftshift(P,1),2),[],1),[],2);
end
function digest=cf_hash(path)

engine=javaMethod('getInstance','java.security.MessageDigest','SHA-256');fid=fopen(path,'rb');assert(fid>=0);
cleanup=onCleanup(@()fclose(fid)); %#ok<NASGU>
while true,b=fread(fid,1024*1024,'*uint8');if isempty(b),break;end;engine.update(typecast(b(:),'int8'));end
digest=lower(reshape(dec2hex(typecast(engine.digest(),'uint8'),2).',1,[]));
end

%% Sequential dipping association; all coordinates are tangent/normal to the current plane.
function result=pair_strip(data,metadata,folder,o,liveFigure)
if nargin<5,liveFigure=[];end
output=fullfile(folder,'stage_03');
E=numel(data.experiments);train=data.trainingExperiments;v=data.knownTopVelocity;
oldDepth=0;oldDip=0;model=struct('velocities',v,'depths',[],'dips',[]);
fields=cell(1,E);for e=1:E,fields{e}=struct('D',data.experiments(e).D0,'U',data.experiments(e).U0);end
summary=table;allPairs=table;result=struct('status','unresolved','model',model,'summary',summary,'pairs',allPairs, ...
 'policy','Data-only sequential proposals. Cancellation-supported does not imply independent rank or a certified reflector.');
for layer=1:o.maximumInterfaces
 fprintf('Stage 03 geometry stripping: attempt %d, current speed %.1f m/s\n',layer,v);
 pair_live_message(liveFigure,sprintf('Step %d: measuring arrivals below the retained interfaces',layer));
 if layer==1
  picks=data.packets;picks.local_id=(1:height(picks)).';
 else
  picks=table;
  for e=1:E
   local=data.experiments(e);f=struct('x',local.xi,'t',(-local.nt/2:local.nt/2-1).'*local.dt);
   for component=1:2
    if component==1,S=fields{e}.D;else,S=fields{e}.U;end
    P=pair_time(S,local);q=pair_pick(P,f,local.fc,v,e,component);
    if isempty(picks),picks=q;else,picks=[picks;q];end %#ok<AGROW>
   end
  end
  picks.local_id=(1:height(picks)).';
 end
 writetable(picks,fullfile(output,sprintf('stripping_%02d_fresh_packets.csv',layer)));
 proposals=pair_proposals(picks,v,o);writetable(proposals,fullfile(output,sprintf('stripping_%02d_geometry_proposals.csv',layer)));
 pair_live_candidates(liveFigure,proposals,oldDepth,oldDip,layer);
 [h,relativeDip,ids,search]=pair_plane(proposals,picks,v,train,o);
 writetable(search,fullfile(output,sprintf('stripping_%02d_plane_search.csv',layer)));
 if isempty(ids),result.status='stopped_insufficient_repeated_geometry';break;end
 pair=proposals(ids,:);
 pair_live_selected(liveFigure,pair,h,relativeDip);
 [h,relativeDip,phaseSearch]=pair_refine_plane(h,relativeDip,pair,picks,v,oldDip,oldDepth,fields,data,train,o,@(hh,dd,count,loss)pair_live_phase(liveFigure,hh,dd,count,loss));
 writetable(phaseSearch,fullfile(output,sprintf('stripping_%02d_phase_refinement.csv',layer)));
 a=deg2rad(oldDip);b=tand(relativeDip);newDip=oldDip+relativeDip;
 newDepth=oldDepth+h/(cos(a)-b*sin(a));
 if newDepth>o.maximumDepth||abs(newDip)>o.maximumDip,result.status='stopped_geometry_bounds';break;end
 [residual,hit,time,tangentP]=pair_plane_residual([h relativeDip],pair,picks,v);
 pair.hit_x_local_m=hit;pair.interaction_time_s=time;pair.tangent_p_s_m=tangentP;
 pair.geometry_score=sum(residual.^2,2);
 pair.hit_x_global_m=zeros(height(pair),1);pair.hit_z_global_m=zeros(height(pair),1);pair.interface_xi_m=zeros(height(pair),1);
 pair_live_message(liveFigure,sprintf('Step %d: testing velocity and cancellation',layer));
 plane=cell(1,E);Cwindows=cell(height(pair),1);Uwindows=Cwindows;
 for e=1:E
  local=data.experiments(e);local.maxModelSpeed=data.maxModelSpeed;
  plane{e}.C=pair_rotate(fields{e}.D,v,tand(oldDip),oldDepth,tand(newDip),newDepth,1,local);
  plane{e}.U=pair_rotate(fields{e}.U,v,tand(oldDip),oldDepth,tand(newDip),newDepth,-1,local);
  plane{e}.Cspace=fftshift(ifft(plane{e}.C,[],2),2);plane{e}.Uspace=fftshift(ifft(plane{e}.U,[],2),2);
 end
 for j=1:height(pair)
  e=pair.experiment_id(j);local=data.experiments(e);
  z=h+b*hit(j);globalX=hit(j)*cos(a)-z*sin(a);xi=globalX/cosd(newDip);
  pair.hit_x_global_m(j)=globalX;pair.hit_z_global_m(j)=newDepth+tand(newDip)*globalX;
  pair.interface_xi_m(j)=xi;
  Cwindows{j}=pair_window(plane{e}.Cspace,xi,time(j),tangentP(j),local);
  Uwindows{j}=pair_window(plane{e}.Uspace,xi,time(j),tangentP(j),local);
 end
 training=ismember(pair.experiment_id,train);
 speeds=linspace(max(1200,.65*v),min(3200,1.5*v),81);loss=zeros(size(speeds));
 for j=1:numel(speeds),loss(j)=pair_velocity_loss(speeds(j),v,pair.tangent_p_s_m(training),Cwindows(training),Uwindows(training));end
 [~,best]=min(loss);lo=speeds(max(1,best-1));hi=speeds(min(numel(speeds),best+1));
 nextV=fminbnd(@(c)pair_velocity_loss(c,v,pair.tangent_p_s_m(training),Cwindows(training),Uwindows(training)),lo,hi,optimset('TolX',.05));
 [~,ratios,kinds]=pair_velocity_loss(nextV,v,pair.tangent_p_s_m,Cwindows,Uwindows);
 pair.cancellation_ratio=ratios;pair.cancellation_direction=repmat("unclassified",height(pair),1);
 pair.cancellation_direction(ratios<o.maximumCancellationRatio&kinds==1)="up_below";
 pair.cancellation_direction(ratios<o.maximumCancellationRatio&kinds==2)="down_below";
 pair.interface=repmat(layer,height(pair),1);pair.training=training;
 energy=cellfun(@(c,u)sum(abs(c(:)).^2+abs(u(:)).^2),Cwindows,Uwindows);
 coherence=cellfun(@(c,u)abs(c(:)'*u(:))/max(realmin,norm(c(:))*norm(u(:))),Cwindows,Uwindows);
 pair.waveform_coherence=coherence;pair.window_energy=energy;
 reliable=energy>.005*max(energy(training))&coherence>.7;
 pair.cancellation_direction(~reliable)="unclassified";
 accepted=training&ratios<o.maximumCancellationRatio&reliable;
 nExperiments=numel(unique(pair.experiment_id(accepted)));
 contrast=abs(nextV-v)/v;gain=pair_velocity_loss(nextV,v,pair.tangent_p_s_m(training),Cwindows(training),Uwindows(training));
 supported=sum(accepted)>=o.minimumPairs&&nExperiments>=o.minimumExperiments&&contrast>=o.minimumContrast&&gain<o.maximumCancellationRatio&&nextV>speeds(1)+1&&nextV<speeds(end)-1;
 status="supported_sequential_proposal";if ~supported,status="unresolved_cancellation_or_contrast";end
 row=table(layer,newDepth,newDip,v,nextV,sum(training),sum(accepted),sum(~training&ratios<o.maximumCancellationRatio&reliable), ...
  sum(accepted&kinds==1),sum(accepted&kinds==2),gain,contrast,status, ...
  'VariableNames',{'interface','depth_m','dip_deg','speed_above_m_s','speed_below_m_s','training_geometry_pairs', ...
  'training_cancellation_pairs','heldout_cancellation_pairs','up_cancellation_pairs','down_cancellation_pairs', ...
  'trimmed_cancellation_ratio','relative_contrast','status'});
 if isempty(summary),summary=row;allPairs=pair;else,summary=[summary;row];allPairs=[allPairs;pair];end %#ok<AGROW>
 writetable(summary,fullfile(output,'stripping_interface_constraints.csv'));writetable(allPairs,fullfile(output,'stripping_model_conditioned_pairs.csv'));
 fprintf('  Proposed z=%.1f, dip=%.3f, speed %.1f: %d geometry / %d cancellation training pairs; trimmed ratio %.3g\n', ...
  newDepth,newDip,nextV,sum(training),sum(accepted),gain);
 if supported
  model.depths(end+1)=newDepth;model.dips(end+1)=newDip;model.velocities(end+1)=nextV;
 end
 pair_live_tested(liveFigure,pair,supported,newDepth,newDip,model,sum(accepted),sum(~training&ratios<o.maximumCancellationRatio&reliable));
 result.summary=summary;result.pairs=allPairs;
 if ~supported,result.status='stopped_unresolved_cancellation';break;end
 for e=1:E
  local=data.experiments(e);local.density=data.density;[fields{e}.D,fields{e}.U]=pair_jump(plane{e}.C,plane{e}.U,v,nextV,local);
 end
 result.model=model;result.status='maximum_search_count_reached';
 oldDepth=newDepth;oldDip=newDip;v=nextV;
 save(fullfile(output,'layer_stripping_checkpoint.mat'),'result','o','-v7');
end
result.summary=summary;result.pairs=allPairs;result.model=model;
result.trainingExperiments=train;result.heldOutExperiments=setdiff(1:E,train);
result.interfaceCountCertified=false;result.independentRankEvaluated=false;
if ~isempty(model.depths)
 modelTable=table((1:numel(model.depths)).',model.depths(:),model.dips(:),model.velocities(2:end).', ...
  'VariableNames',{'interface','depth_m','dip_deg','speed_below_m_s'});
 writetable(modelTable,fullfile(output,'stripping_model.csv'));
end
pair_live_finish(liveFigure,result);
fprintf('Sequential stripping status: %s; %d supported proposals.\n',result.status,numel(model.depths));
end

function P=pair_time(F,d)
S=zeros(d.nt,d.nx);bins=round(d.omega*d.nt*d.dt/(2*pi))+1;
S(bins,:)=fftshift(ifft(F,[],2),2);S(d.nt-bins+2,:)=conj(S(bins,:));P=fftshift(real(ifft(S,[],1)),1);
end

function p=pair_pick(P,f,fc,v,e,component)
dt=mean(diff(f.t));dx=mean(diff(f.x));w=(1-2*(pi*fc*f.t).^2).*exp(-(pi*fc*f.t).^2);half=ceil(3/fc/dt);[~,zero]=min(abs(f.t));w=w(zero+(-half:half));
Z=pair_track_analytic_columns(conv2(P,flipud(w),'same')/sum(w.^2));envelope=abs(Z);
o=struct('halfWidth',max(60,3*dx),'spacing',120,'pmax',.9/v,'minimumAmplitude',.001,'noiseMultiplier',6, ...
 'maximumPeaks',32,'majorRelativeAmplitude',.002,'minimumNodes',5,'maximumGap',2,'fitTolerance',.18/fc,'window',max(3*dt,.4/fc));
c=pair_track_candidates(envelope,f,fc,o);n=height(c);c.time_s=c.peak_time_s;c.slowness_s_m=NaN(n,1);c.sigma_time_s=NaN(n,1);c.sigma_slowness_s_m=NaN(n,1);
c.amplitude_real=NaN(n,1);c.amplitude_imag=NaN(n,1);c.fit_rms_s=NaN(n,1);c.phase_coherence=NaN(n,1);c.ambiguous=false(n,1);
for j=find(c.reason=="pending").'
 q=pair_track_measure(Z,envelope,f,fc,c.x_m(j),c.peak_time_s(j),o);
 c.time_s(j)=q.time;c.slowness_s_m(j)=q.slope;c.sigma_time_s(j)=q.sigmaTime;c.sigma_slowness_s_m(j)=q.sigmaSlope;
 c.amplitude_real(j)=real(q.amplitude);c.amplitude_imag(j)=imag(q.amplitude);c.fit_rms_s(j)=q.rms;c.phase_coherence(j)=q.coherence;c.ambiguous(j)=q.ambiguous;c.reason(j)=q.reason;
end
o.majorAmplitude=.002*max(envelope(:));[c,~]=pair_track_link(c,o);c=c(c.reason=="accepted",:);
p=c(:,{'x_m','time_s','slowness_s_m','sigma_time_s','sigma_slowness_s_m','amplitude_real','amplitude_imag','track_id','track_confidence'});
p.experiment_id=repmat(e,height(p),1);p.component=repmat(component,height(p),1);
fprintf('  Fresh picks E%d component %d: %d\n',e,component,height(p));
end

function q=pair_proposals(p,v,o)
rows=zeros(0,9);
for e=unique(p.experiment_id).'
 d=find(p.experiment_id==e&p.component==1);u=find(p.experiment_id==e&p.component==2);
 for s=d.'
  pd=p.slowness_s_m(s);pu=p.slowness_s_m(u);qd=sqrt(max(eps,1/v^2-pd^2));qu=sqrt(max(eps,1/v^2-pu.^2));
  z=(p.time_s(u)-p.time_s(s))*v^2./(1/qd+1./qu);xs=p.x_m(s)+pd*z/qd;xr=p.x_m(u)-pu.*z./qu;x=(xs+xr)/2;
  b=(pu-pd)./(qd+qu);h=z-b.*x;dip=atand(b);closure=abs(xs-xr);
  good=find(h>o.minimumThickness&h<o.maximumStep&abs(dip)<2*o.maximumDip&closure<100);
  for j=good.'
   amp=sqrt(hypot(p.amplitude_real(s),p.amplitude_imag(s))*hypot(p.amplitude_real(u(j)),p.amplitude_imag(u(j))));
   rows(end+1,:)=[s,u(j),e,h(j),dip(j),x(j),closure(j),amp,sqrt(p.track_confidence(s)*p.track_confidence(u(j)))]; %#ok<AGROW>
  end
 end
end
q=array2table(rows,'VariableNames',{'source_packet','receiver_packet','experiment_id','normal_intercept_m','relative_dip_deg','apparent_x_m','closure_m','amplitude','confidence'});
end

function [h,dip,chosen,search]=pair_plane(q,p,v,train,o)
h=NaN;dip=NaN;chosen=[];search=table;
ids=find(ismember(q.experiment_id,train));if isempty(ids),return;end
zEdges=o.minimumThickness:30:o.maximumStep;dEdges=-o.maximumDip:.25:o.maximumDip;
iz=discretize(q.normal_intercept_m(ids),zEdges);ib=discretize(q.relative_dip_deg(ids),dEdges);good=isfinite(iz)&isfinite(ib);ids=ids(good);iz=iz(good);ib=ib(good);
if isempty(ids),return;end
weights=q.confidence(ids).*sqrt(q.amplitude(ids)/max(q.amplitude(ids)));
% One vote per experiment / 240 m interaction cell / depth-dip cell.
[key,~,group]=unique([iz ib q.experiment_id(ids) round(q.apparent_x_m(ids)/240)],'rows');
votes=accumarray(group,weights,[],@max);H=accumarray(key(:,1:2),votes,[numel(zEdges)-1,numel(dEdges)-1]);H=conv2(H,[1 2 1]'*[1 2 1]/16,'same');
[~,order]=sort(H(:),'descend');tested=[];records=[];bestScore=-Inf;
for candidate=order.'
 if size(tested,1)>=16||H(candidate)<=0,break;end
 [zi,bi]=ind2sub(size(H),candidate);hh=mean(zEdges(zi:zi+1));bb=mean(dEdges(bi:bi+1));
 if ~isempty(tested)&&any(abs(tested(:,1)-hh)<90&abs(tested(:,2)-bb)<.75),continue;end
 tested(end+1,:)=[hh bb]; %#ok<AGROW>
 near=find(ismember(q.experiment_id,train)&abs(q.normal_intercept_m-hh)<90&abs(q.relative_dip_deg-bb)<1.5);
 near=pair_unique_pairs(q,near,q.closure_m(near)+abs(q.normal_intercept_m(near)-hh));
 if numel(near)<o.minimumPairs,continue;end
 fit=fminsearch(@(a)pair_plane_cost(a,q(near,:),p,v,o),[hh bb],optimset('Display','off','MaxIter',100,'TolX',1e-4));
 [r,~,~,~]=pair_plane_residual(fit,q,p,v);cost=sum(r.^2,2);
 take=find(ismember(q.experiment_id,train)&cost<25);
 take=pair_unique_pairs(q,take,cost(take));
 nE=numel(unique(q.experiment_id(take)));span=0;if ~isempty(take),span=max(q.apparent_x_m(take))-min(q.apparent_x_m(take));end
 score=sum(q.confidence(take).*sqrt(q.amplitude(take)/max(q.amplitude(ids))));
 ok=numel(take)>=o.minimumPairs&&nE>=o.minimumExperiments&&span>=o.minimumSpan&&fit(1)>o.minimumThickness&&abs(fit(2))<=o.maximumDip;
 records(end+1,:)=[fit numel(take) nE span score ok]; %#ok<AGROW>
 if ok&&score>bestScore
  bestScore=score;h=fit(1);dip=fit(2);
  chosen=find(cost<25);chosen=pair_unique_pairs(q,chosen,cost(chosen));
 end
 if size(tested,1)>=12,break;end
end
if ~isempty(records),search=array2table(records,'VariableNames',{'normal_intercept_m','relative_dip_deg','training_pairs','experiments','span_m','score','supported'});end
end

function ids=pair_unique_pairs(q,ids,cost)
[~,order]=sort(cost);selected=[];source=[];receiver=[];
for j=ids(order).'
 if ismember(q.source_packet(j),source)||ismember(q.receiver_packet(j),receiver),continue;end
 selected(end+1)=j;source(end+1)=q.source_packet(j);receiver(end+1)=q.receiver_packet(j); %#ok<AGROW>
end
ids=selected(:);
end

function value=pair_plane_cost(a,q,p,v,o)
if a(1)<o.minimumThickness||a(1)>o.maximumStep||abs(a(2))>o.maximumDip,value=1e8+sum(a.^2);return;end
r=pair_plane_residual(a,q,p,v);w=q.confidence.*q.amplitude/max(q.amplitude);value=sum(sum(2*(sqrt(1+r.^2)-1),2).*w);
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

function windows=pair_window(F,xi,time,p,d)
space=[-20 0 20];times=(-ceil(1/d.fc/d.dt):ceil(1/d.fc/d.dt))*d.dt;
spatial=F;query=(xi+space-d.xi(1))/d.dx+1;
if any(query<1|query>d.nx),windows=complex(zeros(numel(space),numel(times)));return;end
left=max(1,min(d.nx-1,floor(query)));fraction=query-left;local=spatial(:,left).*(1-fraction)+spatial(:,left+1).*fraction;
windows=zeros(numel(space),numel(times));
for j=1:numel(space),windows(j,:)=(2/d.nt)*(local(:,j).'*exp(1i*d.omega*(time+p*space(j)+times)));end
end

function [loss,ratio,kind]=pair_velocity_loss(c2,c1,p,C,U)
ratio=Inf(numel(p),1);kind=zeros(numel(p),1);energy=zeros(numel(p),1);
for j=1:numel(p)
 q1=sqrt(max(0,1/c1^2-p(j)^2));q2=sqrt(max(0,1/c2^2-p(j)^2));if q2<=0||q1<=0,continue;end
 a=.5*(1+q1/q2);b=.5*(1-q1/q2);cc=C{j};uu=U{j};total=sum(abs(cc(:)).^2+abs(uu(:)).^2);
 if total<realmin,continue;end;energy(j)=total;
 down=a*cc+b*uu;up=b*cc+a*uu;
 ratios=[sum(abs(up(:)).^2)/max(sum(abs(uu(:)).^2),1e-4*total),sum(abs(down(:)).^2)/max(sum(abs(cc(:)).^2),1e-4*total)];
 [ratio(j),kind(j)]=min(ratios);
end
[values,order]=sort(min(10,ratio));weights=energy(order);
 if isempty(values)||sum(weights)<realmin,loss=1e6;else
  keep=cumsum(weights)<=.8*sum(weights);keep(find(cumsum(weights)>=.8*sum(weights),1))=true;
  loss=sum(values(keep).*weights(keep))/max(realmin,sum(weights(keep)));
 end
end
function candidates=pair_track_candidates(envelope,f,fc,o)
dt=mean(diff(f.t));dx=mean(diff(f.x));step=max(1,round(o.spacing/dx));
stations=find(f.x>=f.x(1)+o.halfWidth&f.x<=f.x(end)-o.halfWidth);stations=stations(1:step:end);
peak=max(envelope(:));rows=zeros(0,6);reasons=strings(0,1);previous=strings(0,1);
for station=1:numel(stations)
 ix=stations(station);trace=envelope(:,ix);noise=median(trace);threshold=max(o.minimumAmplitude*peak,o.noiseMultiplier*noise);
 ids=find(trace(2:end-1)>trace(1:end-2)&trace(2:end-1)>=trace(3:end))+1;
 ids=ids(trace(ids)>max(1e-7*peak,realmin));[~,order]=sort(trace(ids),'descend');accepted=[];oldSelected=[];
 oldThreshold=max(.025*max(trace),.003*peak);
 for index=order.'
  j=ids(index);reason="pending";oldReason="passed_peak_screen_fit_not_checked";
  if trace(j)<oldThreshold,oldReason="old_amplitude_threshold";
  elseif any(abs(f.t(j)-f.t(oldSelected))<=1.5/fc),oldReason="old_25ms_neighbour_rule";
  elseif numel(oldSelected)>=12,oldReason="old_top12_cap";
  else,oldSelected(end+1)=j;end %#ok<AGROW>
  if trace(j)<threshold,reason="below_noise_or_amplitude_floor";
  else
   % Only merge nearby maxima with no clear intervening envelope valley.
   near=accepted(abs(f.t(j)-f.t(accepted))<.6/fc);merged=false;
   for other=near
    valley=min(trace(min(j,other):max(j,other)));
    if valley>.8*min(trace(j),trace(other)),merged=true;break;end
   end
   if merged,reason="unresolved_neighbour";
   elseif numel(accepted)>=o.maximumPeaks,reason="station_budget_cap";
   else,accepted(end+1)=j;end %#ok<AGROW>
  end
  rows(end+1,:)=[station,ix,f.x(ix),f.t(j),trace(j),threshold]; %#ok<AGROW>
  reasons(end+1,1)=reason;previous(end+1,1)=oldReason; %#ok<AGROW>
 end
end
candidates=array2table(rows,'VariableNames',{'station','trace_index','x_m','peak_time_s','envelope_amplitude','detection_threshold'});
candidates.reason=reasons;candidates.previous_peak_screen=previous;
end

%% Slanted local measurement using cached matched fields; no repeated convolutions.
function q=pair_track_measure(Z,envelope,f,fc,x0,t0,o)
dt=mean(diff(f.t));ids=find(abs(f.x-x0)<=o.halfWidth);xx=f.x(ids)-x0;
slopes=linspace(-o.pmax,o.pmax,31).';times=t0+slopes*xx;
samples=pair_track_sample(Z,f.t,times,ids);scores=abs(sum(samples,2))/numel(ids);[~,best]=max(scores);p=slopes(best);
maxima=find(scores>=[-Inf;scores(1:end-1)]&scores>=[scores(2:end);-Inf]);
ambiguous=any(abs(slopes(maxima)-p)>2*(slopes(2)-slopes(1))&scores(maxima)>.9*scores(best));
localTime=zeros(numel(ids),1);weights=localTime;
for k=1:numel(ids)
 expected=t0+p*xx(k);search=find(abs(f.t-expected)<=o.window);
 if isempty(search),q=pair_track_failed(t0,p,'outside_time_window');return;end
 [~,j]=max(envelope(search,ids(k)));j=search(j);offset=0;
 if j>1&&j<numel(f.t)
  a=log(max(envelope(j-1:j+1,ids(k)),realmin));den=a(1)-2*a(2)+a(3);
  if den<0,offset=max(-.5,min(.5,.5*(a(1)-a(3))/den));end
 end
 localTime(k)=f.t(j)+dt*offset;weights(k)=envelope(j,ids(k));
end
scaled=xx(:)/o.halfWidth;A=[ones(numel(ids),1),scaled,scaled.^2];weights=weights/max(max(weights),realmin);
b=(A.*sqrt(weights))\(localTime.*sqrt(weights));residual=localTime-A*b;
normal=A.'*(A.*weights);covariance=pinv(normal)*max((dt/2)^2,mean(residual.^2));
time=b(1);slope=b(2)/o.halfWidth;
[~,centre]=min(abs(f.x-x0));amplitude=pair_track_sample(Z,f.t,time,centre);
aligned=pair_track_sample(Z,f.t,(time+slope*xx),ids);coherence=abs(sum(aligned))/max(sum(abs(aligned)),realmin);
reason="measured";rms=sqrt(mean(residual.^2));
if rms>o.fitTolerance,reason="poor_local_fit";
elseif abs(slope)>=o.pmax,reason="nonphysical_slope";
elseif abs(time-t0)>o.window,reason="shifted_off_candidate";
elseif coherence<.6,reason="poor_phase_coherence";end
inflation=1+2*double(ambiguous);
q=struct('time',time,'slope',slope,'sigmaTime',inflation*max(dt,sqrt(covariance(1,1))), ...
 'sigmaSlope',inflation*max(5e-6,sqrt(covariance(2,2))/o.halfWidth),'amplitude',amplitude, ...
 'rms',rms,'coherence',coherence,'ambiguous',ambiguous,'reason',reason);
end
function values=pair_track_sample(Z,t,times,columns)
% Linear interpolation only in time, for specified spatial columns.
n=size(Z,1);query=(times-t(1))/mean(diff(t))+1;valid=query>=1&query<=n;
left=max(1,min(n-1,floor(query)));fraction=query-left;
index=left+(columns(:).'-1)*n;values=Z(index).*(1-fraction)+Z(index+1).*fraction;values(~valid)=0;
end
function q=pair_track_failed(time,slope,reason)
q=struct('time',time,'slope',slope,'sigmaTime',NaN,'sigmaSlope',NaN,'amplitude',NaN, ...
 'rms',Inf,'coherence',0,'ambiguous',false,'reason',string(reason));
end

%% Link compatible nodes, preserving competing links rather than certifying crossings.
function [c,edges]=pair_track_link(c,o)
n=height(c);c.track_id=zeros(n,1);c.track_nodes=zeros(n,1);c.track_span_m=zeros(n,1);c.track_confidence=zeros(n,1);
rows=zeros(0,5);nextTrack=0;good=find(c.reason=="measured");
for station=unique(c.station(good)).'
 current=find(c.station==station&c.reason=="measured");used=[];
 for j=current.'
  prior=find(c.station<station&c.station>=station-o.maximumGap&c.reason=="measured");
  delta=c.x_m(j)-c.x_m(prior);timeError=abs(c.time_s(j)-c.time_s(prior)-.5*(c.slowness_s_m(j)+c.slowness_s_m(prior)).*delta);
  tolerance=max(.003,3*hypot(c.sigma_time_s(j),c.sigma_time_s(prior)));
  slopeError=abs(c.slowness_s_m(j)-c.slowness_s_m(prior));
  gate=timeError<tolerance&slopeError<max(8e-5,3*hypot(c.sigma_slowness_s_m(j),c.sigma_slowness_s_m(prior)));
  possible=prior(gate);cost=timeError(gate)./tolerance(gate)+slopeError(gate)/8e-5+.2*(station-c.station(possible)-1);
  [cost,order]=sort(cost);possible=possible(order);
  for a=1:min(2,numel(possible)),rows(end+1,:)=[possible(a),j,cost(a),a==1,station-c.station(possible(a))];end %#ok<AGROW>
  available=find(~ismember(c.track_id(possible),used),1);
  if isempty(available),nextTrack=nextTrack+1;c.track_id(j)=nextTrack;
  else,c.track_id(j)=c.track_id(possible(available));used(end+1)=c.track_id(possible(available));end %#ok<AGROW>
  if numel(cost)>1&&cost(2)-cost(1)<.3,c.ambiguous(j)=true;end
 end
end
for id=unique(c.track_id(c.track_id>0)).'
 ids=find(c.track_id==id);span=max(c.x_m(ids))-min(c.x_m(ids));c.track_nodes(ids)=numel(ids);c.track_span_m(ids)=span;
 if numel(ids)<o.minimumNodes||span<(o.minimumNodes-1)*o.spacing,c.reason(ids)="insufficient_spatial_support";
 else
  % A major event needs a sustained strong core, not just one high sample.
  core=movmedian(c.envelope_amplitude(ids),o.minimumNodes,'Endpoints','discard');
  if max(core)<o.majorAmplitude,c.reason(ids)="minor_track_diagnostics_only";
  else,c.reason(ids)="accepted";end
 end
 c.track_confidence(ids)=min(1,numel(ids)/(2*o.minimumNodes))*median(c.phase_coherence(ids));
end
% Crossing/link uncertainty is carried into the kinematic covariance downstream.
c.sigma_time_s(c.ambiguous)=3*c.sigma_time_s(c.ambiguous);
c.sigma_slowness_s_m(c.ambiguous)=3*c.sigma_slowness_s_m(c.ambiguous);
edges=array2table(rows,'VariableNames',{'parent_candidate','child_candidate','link_cost','preferred_proposal','gap_stations'});
end

function z=pair_track_analytic_columns(x)
n=size(x,1);h=zeros(n,1);h(1)=1;if mod(n,2)==0,h(2:n/2)=2;h(n/2+1)=1;else,h(2:(n+1)/2)=2;end
z=ifft(fft(x,[],1).*h,[],1);
end

function output=pair_rotate(F,c,bOld,zOld,bNew,zNew,direction,data)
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
function [D2,U2,t12,r21]=pair_jump(D1,U1,c1,c2,data)
p=data.k./data.omega;q1=sqrt(max(0,1/c1^2-p.^2));q2=sqrt(max(0,1/c2^2-p.^2));
Y1=q1/data.density;Y2=q2/data.density;good=Y1>0&Y2>0;a=zeros(size(p));b=a;t12=a;r21=a;
a(good)=.5*(1+Y1(good)./Y2(good));b(good)=.5*(1-Y1(good)./Y2(good));
t12(good)=2*Y1(good)./(Y1(good)+Y2(good));r21(good)=(Y2(good)-Y1(good))./(Y1(good)+Y2(good));
D2=a.*D1+b.*U1;U2=b.*D1+a.*U1;
end

function [h,dip,trace]=pair_refine_plane(h0,d0,q,p,v,oldDip,oldDepth,fields,data,train,o,liveCallback)
if nargin<12,liveCallback=[];end
% Refine phase alignment on a fixed, balanced strong-pair subset. This avoids
% estimating impedance from geometrically close but phase-misaligned events.
selected=[];
for e=train
 ids=find(q.experiment_id==e&q.amplitude>.02*max(q.amplitude(q.experiment_id==e)));
 [~,order]=sort(q.amplitude(ids),'descend');ids=ids(order(1:min(16,numel(order))));selected=[selected;ids]; %#ok<AGROW>
end
q=q(selected,:);records=[];count=0;bestCost=Inf;best=[0 0];displayBest=[h0 d0];displayCost=Inf;
for dh=-12:2:12
 for db=-1.5:.1:1.5
  u=[dh/8 db/.25];value=evaluate(u);if value<bestCost,bestCost=value;best=u;end
 end
end
u=fminsearch(@evaluate,best+[.01 .01],optimset('Display','off','MaxIter',65,'MaxFunEvals',110,'TolX',.002,'TolFun',1e-5));
h=h0+8*u(1);dip=d0+.25*u(2);trace=array2table(records,'VariableNames',{'normal_intercept_m','relative_dip_deg','speed_below_m_s','phase_loss','objective'});
fprintf('  Phase-refined plane: normal intercept %.2f m, relative dip %.4f deg\n',h,dip);
 function value=evaluate(u)
  hh=h0+8*u(1);dd=d0+.25*u(2);
  if hh<o.minimumThickness||hh>o.maximumStep||abs(dd+oldDip)>o.maximumDip||abs(hh-h0)>25||abs(dd-d0)>1.5
   value=1e4+sum(u.^2);return;
  end
  [res,hit,time,pt]=pair_plane_residual([hh dd],q,p,v);aa=deg2rad(oldDip);bb=tand(dd);newDip=oldDip+dd;
  newDepth=oldDepth+hh/(cos(aa)-bb*sin(aa));C=cell(height(q),1);U=C;
  for e=train
   local=data.experiments(e);rows=find(local.omega>=2*pi*20&local.omega<=2*pi*140);rows=rows(1:3:end);
   local.omega=local.omega(rows);local.maxModelSpeed=data.maxModelSpeed;
   cs=pair_rotate(fields{e}.D(rows,:),v,tand(oldDip),oldDepth,tand(newDip),newDepth,1,local);
   us=pair_rotate(fields{e}.U(rows,:),v,tand(oldDip),oldDepth,tand(newDip),newDepth,-1,local);
   cs=fftshift(ifft(cs,[],2),2);us=fftshift(ifft(us,[],2),2);
   for j=find(q.experiment_id==e).'
    zz=hh+bb*hit(j);gx=hit(j)*cos(aa)-zz*sin(aa);xi=gx/cosd(newDip);
    C{j}=pair_window(cs,xi,time(j),pt(j),local);U{j}=pair_window(us,xi,time(j),pt(j),local);
   end
  end
  speeds=linspace(max(1200,.65*v),min(3200,1.5*v),41);loss=zeros(size(speeds));
  for j=1:numel(speeds),loss(j)=pair_velocity_loss(speeds(j),v,pt,C,U);end
  [phaseLoss,index]=min(loss);value=phaseLoss+.002*median(sum(res.^2,2))+.002*sum(u.^2);
  records(end+1,:)=[hh dd speeds(index) phaseLoss value];count=count+1; %#ok<AGROW>
  improved=value<displayCost;
  if improved,displayBest=[hh dd];displayCost=value;end
  if ~isempty(liveCallback)&&(improved||mod(count,20)==0)
   liveCallback(displayBest(1),displayBest(2),count,displayCost);
  end
  if mod(count,20)==0,fprintf('  Phase fit evaluation %d: z %.2f, dip %.3f, speed %.0f, loss %.3g\n',count,hh,dd,speeds(index),phaseLoss);end
 end
end


%% One live figure. These functions only display results; they do not fit data.
function fig=pair_live_init(x,maximumDepth,topVelocity,plots)
fig=findall(groot,'Type','figure','Tag','Stage_live_interfaces');
if isempty(fig)
 fig=figure('Color','w','Name','Stage 03 | Potential interfaces','Tag','Stage_live_interfaces', ...
  'NumberTitle','off','Position',[60 50 1450 820]);
else
 fig=fig(1);clf(fig);set(fig,'Visible','on');
end
ax=axes('Parent',fig,'Position',[.07 .23 .55 .65]);hold(ax,'on');grid(ax,'on');box(ax,'on');
set(ax,'YDir','reverse','FontName','Arial','FontSize',12);xlabel(ax,'Horizontal position (km)');ylabel(ax,'Depth (km)');
extent=ceil(max(abs(x))/500)*500;extent=max(extent,1000);xlim(ax,[-extent extent]/1000);ylim(ax,[0 min(maximumDepth,2400)]/1000);
title(ax,'Potential interface locations','FontSize',15);
s=struct('ax',ax,'plots',plots,'maximumDepth',maximumDepth,'layer',0,'oldDepth',0,'oldDip',0, ...
 'selectedX',[],'selectedZ',[],'history',{cell(0,7)},'supportData',table,'retained',0,'trialDepth',NaN,'trialDip',NaN);
s.raw=scatter(ax,NaN,NaN,7,[.55 .60 .66],'filled','MarkerEdgeColor','none','MarkerFaceAlpha',.12);
s.selected=scatter(ax,NaN,NaN,18,[.93 .58 .12],'filled','MarkerEdgeColor','none','MarkerFaceAlpha',.5);
s.support=scatter(ax,NaN,NaN,28,[.02 .46 .26],'filled','MarkerEdgeColor','none','MarkerFaceAlpha',.7);
s.keptKey=plot(ax,NaN,NaN,'-','Color',[.12 .29 .60],'LineWidth',1.6);
s.trial=plot(ax,NaN,NaN,'--','Color',[.87 .30 .09],'LineWidth',1.8);
s.legend=legend(ax,[s.raw s.selected s.support s.keptKey s.trial], ...
 {'Other current candidates','Geometry-selected locations','Cancellation-supported locations','Retained plane estimates','Current best trial'}, ...
 'Location','southoutside','NumColumns',2,'AutoUpdate','off','FontSize',10);
velocityAx=axes('Parent',fig,'Position',[.71 ax.Position(2) .24 ax.Position(4)]);
set(velocityAx,'YDir','reverse','FontName','Arial','FontSize',12);
grid(velocityAx,'on');box(velocityAx,'on');
xlabel(velocityAx,'Velocity (m/s)');ylabel(velocityAx,'Depth (km)');
title(velocityAx,'Layer velocities at x = 0','FontSize',15);
s.velocityAx=velocityAx;
hold(velocityAx,'on');
s.velocityProfile=plot(velocityAx,[topVelocity topVelocity],[0 maximumDepth]/1000, ...
 'Color',[.12 .29 .60],'LineWidth',2);
xlim(velocityAx,[min(1200,topVelocity-100) max(3200,topVelocity+100)]);
ylim(velocityAx,ylim(ax));linkaxes([ax velocityAx],'y');
annotation(fig,'textbox',[.71 .015 .24 .065], ...
 'String','Top-layer velocity is supplied. Deeper velocities appear as interfaces are retained.', ...
 'EdgeColor','none','FontSize',10,'Color',[.25 .25 .25]);
label_live_interfaces(fig,plots);
s.status=annotation(fig,'textbox',[.08 .91 .88 .055],'String','Preparing the surface measurements...', ...
 'EdgeColor','none','FontSize',13,'Interpreter','none','VerticalAlignment','middle');
annotation(fig,'textbox',[.07 .015 .55 .065], ...
 'String',{'Dots keep their pair-derived depths; they are not placed on the lines.'; ...
 'Lines are model estimates. Retained locations are potential evidence, not certified interfaces.'}, ...
 'EdgeColor','none','FontSize',10,'Color',[.25 .25 .25],'Interpreter','none');
setappdata(fig,'pairLive',s);drawnow;
end

function pair_live_message(fig,message)
if isempty(fig)||~isgraphics(fig,'figure'),return;end
s=getappdata(fig,'pairLive');set(s.status,'String',message);drawnow limitrate;
end

function [x,z]=pair_live_coordinates(q,oldDepth,oldDip)
% Each point uses its OWN measured time/slope-derived depth and dip.
% No fitted next-plane depth or dip is used to compute this cloud.
a=deg2rad(oldDip);xl=q.apparent_x_m;
zl=q.normal_intercept_m+tand(q.relative_dip_deg).*xl;
x=xl*cos(a)-zl*sin(a);z=oldDepth+xl*sin(a)+zl*cos(a);
end

function pair_live_candidates(fig,q,oldDepth,oldDip,layer)
if isempty(fig)||~isgraphics(fig,'figure'),return;end
s=getappdata(fig,'pairLive');s.layer=layer;s.oldDepth=oldDepth;s.oldDip=oldDip;s.selectedX=[];s.selectedZ=[];
[x,z]=pair_live_coordinates(q,oldDepth,oldDip);valid=isfinite(x)&isfinite(z)&z>=0&z<=s.maximumDepth;
set(s.raw,'XData',x(valid)/1000,'YData',z(valid)/1000);set(s.selected,'XData',NaN,'YData',NaN);set(s.trial,'XData',NaN,'YData',NaN);
set(s.status,'String',sprintf('Step %d: finding coherent areas among %d pair candidates | %d estimates retained',layer,height(q),s.retained));
s=pair_live_record(s,'candidate cloud',NaN,NaN,0,NaN);setappdata(fig,'pairLive',s);drawnow;
end

function pair_live_selected(fig,q,h,dip)
if isempty(fig)||~isgraphics(fig,'figure'),return;end
s=getappdata(fig,'pairLive');[s.selectedX,s.selectedZ]=pair_live_coordinates(q,s.oldDepth,s.oldDip);
set(s.selected,'XData',s.selectedX/1000,'YData',s.selectedZ/1000);setappdata(fig,'pairLive',s);
pair_live_phase(fig,h,dip,0,NaN);
end

function pair_live_phase(fig,h,relativeDip,count,loss)
if isempty(fig)||~isgraphics(fig,'figure'),return;end
s=getappdata(fig,'pairLive');a=deg2rad(s.oldDip);b=tand(relativeDip);
depth=s.oldDepth+h/(cos(a)-b*sin(a));dip=s.oldDip+relativeDip;
xx=s.selectedX(isfinite(s.selectedX));if isempty(xx),xx=s.ax.XLim*1000;end
xx=linspace(min(xx),max(xx),120);zz=depth+tand(dip)*xx;
set(s.trial,'XData',xx/1000,'YData',zz/1000);
s.trialDepth=depth;s.trialDip=dip;
upper=min(s.maximumDepth,max(2400,max(zz)+450));ylim(s.ax,[0 upper]/1000);
if count==0
 message=sprintf('Step %d: initial geometry estimate at %.1f m | refining depth and dip',s.layer,depth);
else
 message=sprintf('Step %d: refining phase, evaluation %d | best trial %.1f m, %.3f degrees | %d estimates retained',s.layer,count,depth,dip,s.retained);
end
set(s.status,'String',message);s=pair_live_record(s,'phase refinement',depth,dip,count,loss);setappdata(fig,'pairLive',s);drawnow limitrate;
end

function pair_live_tested(fig,pair,supported,depth,dip,model,nFit,nCheck)
if isempty(fig)||~isgraphics(fig,'figure'),return;end
s=getappdata(fig,'pairLive');[x,z]=pair_live_coordinates(pair,s.oldDepth,s.oldDip);
pass=pair.cancellation_direction~="unclassified";
if supported
 depthEdges=[0 model.depths s.maximumDepth]/1000;
 profileDepth=repelem(depthEdges,2);
 set(s.velocityProfile,'XData',repelem(model.velocities,2),'YData',profileDepth(2:end-1));
 xlim(s.velocityAx,[min(1200,min(model.velocities)-100) max(3200,max(model.velocities)+100)]);
 rows=table(repmat(s.layer,sum(pass),1),pair.source_packet(pass),pair.receiver_packet(pass), ...
  pair.experiment_id(pass),x(pass),z(pass),pair.cancellation_ratio(pass),pair.training(pass), ...
  'VariableNames',{'interface','source_packet','receiver_packet','experiment_id','x_m','pair_depth_m','cancellation_ratio','training'});
 if isempty(s.supportData),s.supportData=rows;else,s.supportData=[s.supportData;rows];end
 set(s.support,'XData',s.supportData.x_m/1000,'YData',s.supportData.pair_depth_m/1000);
 xx=linspace(min(x(pass)),max(x(pass)),100);zz=depth+tand(dip)*xx;
 plot(s.ax,xx/1000,zz/1000,'-','Color',[.12 .29 .60],'LineWidth',1.6,'HandleVisibility','off');
 labelX=min(s.ax.XLim(2)-.2,max(xx)/1000+.12);labelZ=(depth+tand(dip)*labelX*1000)/1000;
 text(s.ax,labelX,labelZ,sprintf('I%d: %.0f m\n%d fit / %d check',s.layer,depth,nFit,nCheck), ...
  'FontSize',10,'VerticalAlignment','bottom','BackgroundColor','w','Margin',2,'Interpreter','none','HandleVisibility','off');
 s.retained=s.retained+1;
 set(s.status,'String',sprintf('Step %d retained: %.1f m, %.3f degrees | %d fitting and %d held-out locations pass',s.layer,depth,dip,nFit,nCheck));
 set(s.raw,'XData',NaN,'YData',NaN);set(s.selected,'XData',NaN,'YData',NaN);set(s.trial,'XData',NaN,'YData',NaN);
 s=pair_live_record(s,'retained',depth,dip,0,NaN);
else
 set(s.status,'String',sprintf('Step %d not retained: cancellation or contrast checks failed',s.layer));
 s=pair_live_record(s,'not retained',depth,dip,0,NaN);
end
setappdata(fig,'pairLive',s);drawnow;pair_live_save(fig,false);
end

function s=pair_live_record(s,stage,depth,dip,count,loss)
time=char(datetime('now','TimeZone','Europe/Zurich','Format','yyyy-MM-dd HH:mm:ss'));
s.history(end+1,:)={time,stage,s.layer,depth,dip,count,loss};
end

function pair_live_finish(fig,result)
if isempty(fig)||~isgraphics(fig,'figure'),return;end
s=getappdata(fig,'pairLive');
if strcmp(result.status,'stopped_insufficient_repeated_geometry')
 reason='no further interface had repeated geometric support';
elseif strcmp(result.status,'stopped_unresolved_cancellation')
 reason='the next candidate failed cancellation checks';
elseif strcmp(result.status,'stopped_geometry_bounds')
 reason='the next candidate exceeded the search bounds';
else
 reason='the configured search limit was reached';
end
set(s.status,'String',sprintf('Finished: %d potential interface estimates retained | Stopped because %s',numel(result.model.depths),reason));
set(s.raw,'XData',NaN,'YData',NaN);set(s.selected,'XData',NaN,'YData',NaN);set(s.trial,'XData',NaN,'YData',NaN);
legend(s.ax,[s.support s.keptKey],{'Cancellation-supported pair locations','Retained plane estimates'}, ...
 'Location','southoutside','NumColumns',2,'AutoUpdate','off','FontSize',11);
s=pair_live_record(s,'finished',NaN,NaN,0,NaN);setappdata(fig,'pairLive',s);drawnow;pair_live_save(fig,true);
end

function pair_live_save(fig,saveNative)
if isempty(fig)||~isgraphics(fig,'figure'),return;end
s=getappdata(fig,'pairLive');s.ax.Toolbar.Visible='off';s.velocityAx.Toolbar.Visible='off';
print(fig,fullfile(s.plots,'stage_03_live_interfaces.png'),'-dpng','-r300');
output=fullfile(fileparts(s.plots),'stage_03');
if saveNative,savefig(fig,fullfile(output,'stage_03_live_interfaces.fig'));end
history=cell2table(s.history,'VariableNames',{'time_local','stage','interface','depth_m','dip_deg','evaluation','objective'});
writetable(history,fullfile(output,'live_plot_history.csv'));
if ~isempty(s.supportData),writetable(s.supportData,fullfile(output,'live_plot_points.csv'));end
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
