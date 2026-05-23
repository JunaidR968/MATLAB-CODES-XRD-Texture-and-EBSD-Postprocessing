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
  crystalSymmetry('6/mmm', [3 3 4.7], 'X||a*', 'Y||b', 'Z||c*', 'mineral', 'HCP', 'color', [0.53 0.81 0.98]),...
  crystalSymmetry('4/mmm', [5.8 5.8 3.2], 'mineral', 'Tin beta', 'color', [0.56 0.74 0.56])};


% plotting convention
pC = plottingConvention(-zvector,xvector);  %%% FLIPPING ABOUT Y AXIS TO GET IMAGE SIMILAR TO HKL


%% Specify File Names

% path to files
pname = 'G:\jUNAID\ebsd\EBSD Data\09-04-2026_Ti_980_Gleeble_High_Strain_y_nd_nc';

% which files to be imported
fname = [pname '\Ti_980_Gleeble Specimen 1 Site 22 Map Data 9.ctf'];

%% Import the Data

% create an EBSD variable containing the data
ebsd = EBSD.load(fname,CS,'interface','ctf',...
  'convertEuler2SpatialReferenceFrame');
ebsd.how2plot = pC;

%% Correct Data

ebsd = rotate(ebsd,rotation('axis',xvector,'angle',90*degree),'keepXY')

figure(1)
plot(ebsd('HCP'),ebsd('HCP').orientations)

figure(2)
ori =ebsd('HCP').orientations;
odf = calcODF(ori,'halfwidth',10*degree);
h=[Miller(0,0,0,1,odf.CS)];plotPDF(odf,h,'antipodal','silent')

% plotSection(odf,'phi2',45*degree,'contourf')

