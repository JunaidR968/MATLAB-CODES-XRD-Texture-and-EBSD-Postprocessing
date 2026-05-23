%% --- 1. Select ONE parent grain (click) ---
figure
plot(job.parentGrains)
title('Click a parent grain')

[xc,yc] = ginput(1);
pg = job.parentGrains(job.parentGrains.findByLocation([xc,yc]));

%% --- 2. Extract child grains inside this parent ---
childGrains = job.childGrains;

c = centroid(childGrains);   % vector3d object in MTEX 6.1
x = c.x;
y = c.y;

bx = pg.boundary.x;
by = pg.boundary.y;

in = inpolygon(x, y, bx, by);
cg = childGrains(in);

%% --- 3. Define Burgers OR ---
csBeta  = job.parentGrains.CS;
csAlpha = job.childGrains.CS;

p2c = orientation.Burgers(csBeta, csAlpha);

%% --- 4. Compute 12 variants for this parent ---
ori_beta = pg.meanOrientation;
variantsTheo = variants(p2c, ori_beta);

%% --- 5. Assign variant IDs ---
ori_alpha = cg.meanOrientation;

variantId = nan(length(cg),1);
misfit    = nan(length(cg),1);

for j = 1:length(cg)
    ang = angle(ori_alpha(j), variantsTheo);
    [misfit(j), variantId(j)] = min(ang);
end

%% --- 6. Filter poor matches ---
variantId(misfit > 3*degree) = NaN;

%% --- 7. Create IPF key (for orientation coloring) ---
ipfKey = ipfColorKey(cg.CS);
ipfKey.inversePoleFigureDirection = zvector;   % ND (change if needed)

oriColor = ipfKey.orientation2color(cg.meanOrientation);

%% --- 8. Plot: Variant + Orientation overlay ---
figure
plot(cg, variantId)          % variant map
mtexColorbar
hold on

plot(cg, oriColor, 'facealpha', 0.4)   % orientation overlay
plot(pg.boundary,'linecolor','k','linewidth',2)

hold off
title('Variant map + IPF orientation overlay')

%% --- 9. Variant distribution ---
figure
histogram(variantId,1:13)
xlabel('Variant ID')
ylabel('Frequency')
title('Variant distribution (selected parent grain)')

%% --- 10. Quick checks ---
disp('Unique variants:')
disp(unique(variantId))

disp('Mean misfit (degree):')
disp(mean(misfit,'omitnan')/degree)