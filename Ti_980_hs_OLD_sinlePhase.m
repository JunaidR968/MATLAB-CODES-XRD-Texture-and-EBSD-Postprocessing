%%% Work with matlab 2023 and mtex 6.1
%% Import Script for EBSD Data
%
% This script was automatically created by the import wizard. You should
% run the whole script or parts of it in order to import your data. There
% is no problem in making any changes to this script.

%% Specify Crystal and Specimen Symmetries

% crystal symmetry
CS = {... 
  'notIndexed',...
  crystalSymmetry('6/mmm', [3 3 4.7], 'X||a*', 'Y||b', 'Z||c*', 'mineral', 'Ti-Hex', 'color', [0.53 0.81 0.98]),...
  crystalSymmetry('m-3m', [3.2 3.2 3.2], 'mineral', 'Titanium cubic', 'color', [0.56 0.74 0.56])};

% plotting convention
pC = plottingConvention(-zvector,xvector);


%% Specify File Names

%% Specify File Names

% path to files
pname = 'G:\jUNAID\ebsd\EBSD Data\13-03-2026_Ti6242_1050AC_nd_rd_c';

% which files to be imported
fname = [pname '\1050AC Specimen 1 Site 11 Map Data 10.ctf'];


% path to files

% % path to files
% pname = 'G:\jUNAID\ebsd\EBSD Data\09-04-2026_Ti_980_Gleeble_High_Strain_y_nd_nc';
% 
% % which files to be imported
% fname = [pname '\Ti_980_Gleeble Specimen 1 Site 2 Map Data 1.ctf'];


%pname = 'G:\jUNAID\ebsd\EBSD Data\09-04-2026_Ti_980_Gleeble_High_Strain_y_nd_nc';

%fname = [pname '\Ti_980_Gleeble Specimen 1 Site 22 Map Data 9.ctf'];
%single TiHex phase did not work

% which files to be imported
%fname = [pname '\Ti_980_Gleeble Specimen 1 Site 22 Map Data 9.ctf'];

%fname = [pname '\Ti_980_Gleeble Specimen 1 Site 11 Map Data 4.ctf']; %%%
%single TiHex phase work


% %% Specify File Names
% 
% % path to files
% pname = 'G:\jUNAID\ebsd\EBSD Data\18-04-2026_Ti_Gleeble_980_high_strain';
% 
% % which files to be imported
% fname = [pname '\Ti_980_G_HS_Y_ND Specimen 1 Site 10 Map Data 4.ctf'];




%% Import the Data

% create an EBSD variable containing the data
ebsd = EBSD.load(fname,CS,'interface','ctf',...
  'convertEuler2SpatialReferenceFrame');
ebsd.how2plot = pC;

%% Correct Data

ebsd = rotate(ebsd,rotation('axis',xvector,'angle',90*degree),'keepXY')

figure(1)
plot(ebsd('Ti-Hex'),ebsd('Ti-Hex').orientations)
filename = sprintf('Ti6242_980_HR');
fullName = [filename '.tif'];
exportgraphics(gcf, fullName, 'Resolution', 300);


%%% Defining orientation relationship

beta2alpha = orientation.Burgers(ebsd('Titanium cubic').CS,ebsd('Ti-Hex').CS)

[grains,ebsd.grainId] = calcGrains(ebsd('indexed'),'threshold',1.5*degree);

job = parentGrainReconstructor(ebsd, grains);

job.p2c = beta2alpha;

job.calcVariantGraph('threshold',1.5*degree)

job.clusterVariantGraph('numIter',3)

job.calcParentFromVote

% define a color key
csCubic = crystalSymmetry('m-3m');

ipfKey = ipfColorKey(csCubic);
%ipfKey = ipfColorKey(ebsd('Titanium cubic'));
ipfKey.inversePoleFigureDirection = vector3d.Z;

% plot the result
figure(2)
color = ipfKey.orientation2color(job.parentGrains.meanOrientation);
plot(job.parentGrains, color, 'figSize', 'large')
job.mergeSimilar('threshold',5*degree)
filename = sprintf('Ti6242_980_HR_PRIOR_BETA');
fullName = [filename '.tif'];
exportgraphics(gcf, fullName, 'Resolution', 300);

% plot the result
figure(3)
color = ipfKey.orientation2color(job.parentGrains.meanOrientation);
plot(job.parentGrains, color, 'figSize', 'large')
filename = sprintf('Ti6242_980_HR_PRIOR_BETA_CLEANED1');
fullName = [filename '.tif'];
exportgraphics(gcf, fullName, 'Resolution', 300);

figure(4)
job.mergeInclusions('maxSize',200)
color=ipfKey.orientation2color(job.parentGrains.meanOrientation);
plot(job.parentGrains,color,'figSize','large')

filename = sprintf('Ti6242_980_HR_PRIOR_BETA_CLEANED2');
fullName = [filename '.tif'];
exportgraphics(gcf, fullName, 'Resolution', 300);

figure(5)
plot(ebsd('Ti-Hex'),ebsd('Ti-Hex').orientations,'figSize','large')
hold on
parentGrains=smooth(job.grains,5);
plot(parentGrains(161).boundary,'lineWidth',5,'lineColor','Black')
hold off


%%%%%%%%% pLOT ORIENTATION %%%%%%

figure(5)
ori =ebsd('Ti-Hex').orientations;
odf = calcODF(ori,'halfwidth',10*degree);
h=[Miller(0,0,0,1,odf.CS)];plotPDF(odf,h,'antipodal','silent')

filename = sprintf('Ti6242_980_HR_ALPHA_PF0001');
fullName = [filename '.tif'];
exportgraphics(gcf, fullName, 'Resolution', 300);

figure(6)
ori = job.parentGrains.meanOrientation;
odf = calcODF(ori,'halfwidth',10*degree);

plotSection(odf,'phi2',45*degree,'contourf')
filename = sprintf('Ti6242_980_HR_PRIORBETA_FI2_45');
fullName = [filename '.tif'];
exportgraphics(gcf, fullName, 'Resolution', 300);

figure(7)
odf.SS = specimenSymmetry('222')
plotSection(odf,'phi2',45*degree,'contourf')
filename = sprintf('Ti6242_980_HR_PRIORBETA_FI2_45_SYMMETRY');
fullName = [filename '.tif'];
exportgraphics(gcf, fullName, 'Resolution', 300);