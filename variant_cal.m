figure(5)
plot(ebsd('Ti-Hex'), ebsd('Ti-Hex').orientations, 'figSize','large')
hold on

% --- smooth parent grains ---
parentGrains = smooth(job.grains,5);

% --- select parent grain ---
pg = parentGrains(161);

% --- plot its boundary ---
plot(pg.boundary,'lineWidth',5,'lineColor','Black')

% --- Extract EBSD pixels of alpha phase ---
ebsd_alpha = ebsd('Ti-Hex');   % ✅ separate variable

% --- Find pixels inside selected parent grain ---
in = inpolygon(ebsd_alpha.x, ebsd_alpha.y, ...
               pg.boundary.x, pg.boundary.y);

ebsd_child = ebsd_alpha(in);   % ✅ correct indexing

% --- Burgers OR ---
csBeta  = pg.CS;
csAlpha = ebsd_child.CS;

p2c = orientation.Burgers(csBeta, csAlpha);

% --- Compute variants ---
ori_beta = pg.meanOrientation;
variantsTheo = variants(p2c, ori_beta);

% --- Assign variant IDs ---
ori_alpha = ebsd_child.orientations;

variantId = nan(length(ori_alpha),1);

for j = 1:length(ori_alpha)
    ang = angle(ori_alpha(j), variantsTheo);
    [~, variantId(j)] = min(ang);
end

% --- Plot variant numbers (reduced density to avoid clutter) ---
text(ebsd_child(1:12:end), string(variantId(1:12:end)), ...
    'FontSize',8,'Color','k','HorizontalAlignment','center')

hold off

pause;

% --- Remove NaNs (unassigned / bad fits) ---
valid = ~isnan(variantId);
v = variantId(valid);

% --- Count occurrences of each variant (1–12) ---
counts = histcounts(v, 1:13);

% --- Convert to fraction (weight) ---
weights = counts / sum(counts);

% --- Plot bar chart ---
figure
bar(1:12, weights)

xlabel('Variant ID')
ylabel('Weight fraction')
title('Variant distribution (selected parent grain)')

% --- Optional formatting ---
xticks(1:12)
grid on
pause;


%%% orientation of the selected prior beta
%% --- 1. Get beta orientation ---
ori_beta = pg.meanOrientation;   % selected parent grain

csBeta = pg.CS;

%% --- 2. Create a sharp ODF around this orientation ---
% small halfwidth → nearly delta function
odf_beta = calcODF(ori_beta, ...
    'halfwidth', 5*degree);

%% --- 3. Plot phi2 = 45° section ---
figure
odf_beta.SS = specimenSymmetry('222')
plotSection(odf_beta,'phi2',45*degree,'contourf')

mtexColorbar
title('\phi_2 = 45° ODF section (prior \beta grain)')

pause;

%% --- 1. Get alpha orientations ---
ori_alpha = ebsd_child.orientations;
csAlpha   = ebsd_child.CS;

%% --- 2. Define (0001) pole ---
h = Miller(0,0,0,1,csAlpha);

%% --- 3. Compute pole directions ---
poles = ori_alpha * h;

%% --- 4. Plot poles ---
figure
plot(poles, ...
    'antipodal', ...
    'MarkerSize', 4)

hold on

%% --- 5. Add variant labels ---
% (reduce density to avoid clutter if needed)
step = 10;   % change to 1 for all points

for i = 1:step:length(poles)
    if ~isnan(variantId(i))
        text(poles(i), num2str(variantId(i)), ...
            'FontSize', 8, ...
            'Color', 'k', ...
            'HorizontalAlignment','center')
    end
end

hold off
title('(0001) pole figure with variant labels')