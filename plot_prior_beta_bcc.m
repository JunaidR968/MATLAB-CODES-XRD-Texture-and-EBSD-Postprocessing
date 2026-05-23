%% Crystal symmetry for HCP Titanium (α-Ti)
CS = { ...
  'notIndexed',...
  crystalSymmetry('622', [2.95 2.95 4.68], ...
  'mineral', 'Ti (alpha)', 'color', 'light blue'),...
  crystalSymmetry('432', [3.3 3.3 3.3], ...
  'mineral', 'Ti (beta)', 'color', 'light green')};

% csBeta = crystalSymmetry('432',[3.3 3.3 3.3],'mineral','Ti (beta)');
% csAlpha = crystalSymmetry('622',[3 3 4.7],'mineral','Ti (alpha)');

%% MTEX plotting convention
% setMTEXpref('xAxisDirection','north');
% setMTEXpref('zAxisDirection','intoPlane');
% plotting convention
pC = plottingConvention(-zvector,xvector);

% %% File path
% fname = 'Ti_980_Gleeble Specimen 1 Site 22 Map Data 9.ctf';

%% Specify File Names

% path to files
pname = 'G:\jUNAID\ebsd\EBSD Data\09-04-2026_Ti_980_Gleeble_High_Strain_y_nd_nc';

% which files to be imported
fname = [pname '\Ti_980_Gleeble Specimen 1 Site 16Map Data 6.ctf'];
%fname = [pname '\Ti_980_Gleeble Specimen 1 Site 22 Map Data 9.ctf'];

% %% Load EBSD data
% ebsd = EBSD.load(fname, CS, ...
%   'interface','ctf', ...
%   'convertEuler2SpatialReferenceFrame');
% 
% 
% ebsd = rotate(ebsd,rotation('axis',xvector,'angle',90*degree),'keepXY')

%% Import the Data

% create an EBSD variable containing the data
ebsd = EBSD.load(fname,CS,'interface','ctf');
ebsd.how2plot = pC;

ebsd

%% Correct Data

ebsd = rotate(ebsd,rotation('axis',xvector,'angle',90*degree),'keepXY')

plot(ebsd('Ti (alpha)'),ebsd('Ti (alpha)').orientations)


%ebsd = rotate(ebsd,rotation('axis',xvector,'angle',90*degree));
% ebsd = rotate(ebsd,rotation('axis',yvector,'angle',-90*degree));


% plot(ebsd('Ti (alpha)').orientations,ebsd('Ti (alpha)').orientations,'figSize','large')





% ebsd=ebsd('Ti (alpha)')
% %% Keep only indexed points
% %ebsd = ebsd('indexed');
% 
% %% ---------------------------
% %% IPF Map (Z direction)
% %% ---------------------------
% ipfKey = ipfColorKey(ebsd);
% ipfKey.inversePoleFigureDirection = zvector;
% 
% figure
% plot(ebsd, ipfKey.orientation2color(ebsd.orientations))
% mtexColorbar
% title('IPF Map (Z direction) - HCP Ti')
% 

beta2alpha = orientation.Burgers(ebsd('Ti (beta)').CS,ebsd('Ti (alpha)').CS)



[grains,ebsd.grainId] = calcGrains(ebsd('indexed'),'threshold',1.5*degree);

job = parentGrainReconstructor(ebsd, grains);

job.p2c = beta2alpha

job.calcVariantGraph('threshold',1.5*degree)

job.clusterVariantGraph('numIter',3)

job.calcParentFromVote

% define a color key
ipfKey = ipfColorKey(ebsd('Ti (Beta)'));
ipfKey.inversePoleFigureDirection = vector3d.Z;

% plot the result
color = ipfKey.orientation2color(job.parentGrains.meanOrientation);
plot(job.parentGrains, color, 'figSize', 'large')

job.mergeSimilar('threshold',5*degree)

% plot the result
color = ipfKey.orientation2color(job.parentGrains.meanOrientation);
plot(job.parentGrains, color, 'figSize', 'large')


%for i=10:10:200
i=100;
job.mergeInclusions('maxSize',i)
color=ipfKey.orientation2color(job.parentGrains.meanOrientation);
plot(job.parentGrains,color,'figSize','large')



filename = sprintf('980_HS_SMALL_IPFZ-CLEANED40_%d', i);
fullName = [filename '.tif'];
exportgraphics(gcf, fullName, 'Resolution', 300);


% figure(3)
% parentEBSD=job.calcParentEBSD;
% %plot the result
% 
% plot(parentEBSD('Ti (beta)'),parentEBSD('Ti (beta)').orientations,'figSize','large')


%end
figure(3)

variants=job.calcVariants % associate to each packet id a color and plot
color=ind2color(job.transformedGrains.packetId);
plot(job.transformedGrains,color,'faceAlpha',0.5)
hold on 
parentGrains=smooth(job.parentGrains,10);
plot(parentGrains.boundary,'linewidth',3)% outline a specific parent graingrain
Selected=parentGrains(parentGrains.findByLocation([287,399]))
% hold on 
% plot(grainSelected.boundary,'linewidth',3,'lineColor','w')
hold off

% identify childs of the selected parent grain
childGrains=job.grainsPrior(job.mergeId==grainSelected.id);

% plot these childs
 
plot(childGrains,childGrains.meanOrientation)

% and top the parent grain boundary

hold on

plot(grainSelected.boundary,'linewidth',2)

hold off

% ori = job.parentGrains.meanOrientation;
% 
% % odf = calcODF(ori);
% 
% odf = calcODF(ori,'halfwidth',10*degree);
% plotSection(odf,'phi2',45*degree,'contourf')
