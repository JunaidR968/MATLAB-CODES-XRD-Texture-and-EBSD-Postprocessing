%% ===============================
%  INPUT (already available)
%  pg           → selected parent grain (beta)
%  variantId    → variant IDs (1–12) for pixels
%  ebsd_child   → alpha pixels inside that parent
%% ===============================

%% --- 1. Compute variant weights ---
valid = ~isnan(variantId);
v = variantId(valid);

counts = histcounts(v,1:13);       % 12 variants
weights = counts(:) / sum(counts); % normalize

%% --- 2. Define Burgers OR ---
csBeta  = pg.CS;
csAlpha = ebsd_child.CS;

p2c = orientation.Burgers(csBeta, csAlpha);

%% --- 3. Compute 12 variants from parent ---
ori_beta = pg.meanOrientation;

variantsTheo = variants(p2c, ori_beta);

% --- IMPORTANT: enforce correct symmetry (fix error) ---
variantsTheo = orientation(variantsTheo, csAlpha);

%% --- 4. Expand orientations using weights (robust method) ---
scale = 300;   % increase for smoother PF

counts_scaled = round(weights * scale);

ori_expanded = orientation;   % empty container

for i = 1:length(variantsTheo)
    if counts_scaled(i) > 0
        ori_expanded = [ori_expanded; ...
            repmat(variantsTheo(i), counts_scaled(i), 1)];
    end
end

% --- enforce symmetry again (safe) ---
ori_expanded = orientation(ori_expanded, csAlpha);

%% --- 5. Define (0001) pole ---
h = Miller(0,0,0,1,csAlpha);

%% --- 6. Plot predicted pole figure ---
figure
plotPDF(ori_expanded, h, ...
    'contourf', ...
    'antipodal', ...
    'resolution', 5*degree)

title('(0001) pole figure (predicted from variant weights + beta orientation)')

%% --- 7. OPTIONAL: Experimental comparison ---
figure
plotPDF(ebsd_child.orientations, h, ...
    'contourf', ...
    'antipodal', ...
    'resolution', 5*degree)

title('Experimental (0001) pole figure')