
% FEA Simulator (2D Deflection & 3D Thermal/Structural)

%IMPORTANT NOTES:
% 1) This code was built for a course project and Is far from perfect, lots of
% development is needed on this program before it should be used for any
% final review stages of part analysis.
% 2) This code works great for Single component analysis opperations but
% tends to struggle with Assemblys. The program can recognize multiple
% bodys in an STL upload but needs an improved relation system to compute
% forces on multiple bodys.
% 3) To run this program you must have the "Differential Equation Toolbox" 
% and the "Statistics and Machine Learning Toolbox"

%Header: 
% The problem this code solves is simulating real world force applications
% on engineering designs before testing them in the real world. This can 
% save engineers lots of time and money alowing them to test designs before
% the prototyping stages.

% This project provided many challenges of working through complicated 
% function designs but the largest challenge we faced was learning how
% to utilize the differential equation tool box to work with the 
% premade functions for Finite Element Analysis. This project was a huge
% learning curve and took a lot of upfront research on youtube and matlabs
% provided example code to understand not only how to build our script but
% what this platform is capable of letting us design. On top of using new
% functions this project also aclellowed us to apply most if not all of the
% skills we learned over the past 3 months in this matlab course.


%clc; clear; close all;

%% 1. Unified Material Property Database
% Properties: E (youngs modulus) (Pa), nu (poison ratio), CTE (coefficient of thermal expansion) (1/°C), rho (density) (kg/m^3), yieldStr (Pa)
materials = struct();
materials.Copper   = struct('E', 117e9, 'nu', 0.34,  'CTE', 16.50e-6, 'rho', 8960, 'yieldStr', 70e6);
materials.Invar    = struct('E', 137e9, 'nu', 0.28, 'CTE', 1.00e-6,  'rho', 8100, 'yieldStr', 240e6);
materials.Aluminum = struct('E', 69e9,  'nu', 0.33,  'CTE', 23.60e-6, 'rho', 2713, 'yieldStr', 241e6);
materials.Steel    = struct('E', 200e9, 'nu', 0.29,  'CTE', 11.70e-6, 'rho', 7861, 'yieldStr', 248e6); 
materials.Titanium = struct('E', 114e9, 'nu', 0.34,  'CTE', 8.60e-6,  'rho', 4430, 'yieldStr', 880e6); 


validMaterialNames = fieldnames(materials);

% Store results across multiple runs for the final PDF report
simHistory = [];
runCount = 0;
runAgain = true;

%% 2. Main Multi-Run Simulation Loop
while runAgain
    close all;
    runCount = runCount + 1;

    fprintf('\n=========================================================\n');
    fprintf('            UNIFIED FEA SIMULATION — RUN #%d             \n', runCount);
    fprintf('=========================================================\n');

    % Top-Level Dimension Selection: 2D vs. 3D FEA
    feaDim = promptChoice('Select FEA type — 2D or 3D? (2d/3d): ', ...
        {["2d", "2"], ["3d", "3"]}, ["2d", "3d"], '[Error] Please enter "2D" or "3D".\n');

    % =====================================================================
    % BRANCH A: 2D BENDING DEFLECTION CURVE + 4-SNAPSHOT DASHBOARD
    % =====================================================================
    if feaDim == "2d"
        % --- A1. Select & Scale STL ---
        [gm, fileName, ~, ~, trueDims_mm, ~, canceled] = loadAndScaleSTL(true, true);
        if canceled
            disp("File selection canceled.");
        else
            partLength = max(trueDims_mm) / 1000;

            % --- A2. Display Face Numbers & Axes ---
            figure("Name", "Step 1: Part Setup", "Color", "k");
            pdegplot(gm, FaceLabels="on", FaceAlpha=0.35);
            axis equal; view(3);
            xlabel("X (m)"); ylabel("Y (m)"); zlabel("Z (m)");
            title("Step 1: Identify Fixed Face, Loaded Face, and Push Direction", "FontSize", 13);
            drawnow;

            % --- A3. Interactive Command Window Inputs ---
            fprintf("\n--- SIMULATION SETUP ---\n");
            fixedFace = input("Enter FIXED (held/mounted) face number: ");
            loadedFace = input("Enter LOADED (pushed) face number: ");
            F = input("Enter force in Newtons (e.g., 500): ");

            [matName, mProps] = promptMaterialChoice(materials, validMaterialNames, ...
                "Select Material [Steel, Aluminum, Titanium, Copper, Invar, or Custom]: ", false);

            fprintf("\nLook at the X, Y, Z arrows in Figure 1. Which direction pushes the loaded face?\n");
            fprintf("  1 = -X   |   2 = +X\n  3 = -Y   |   4 = +Y\n  5 = -Z   |   6 = +Z\n");
            dirChoice = input("Enter direction numberno (1-6): ");
            dirs = [-1 0 0; 1 0 0; 0 -1 0; 0 1 0; 0 0 -1; 0 0 1];
            forceDir = dirs(dirChoice, :);

            % --- A4. Auto-Mesh & Solve FEA Model ---
            model = femodel(AnalysisType="structuralStatic", Geometry=gm);
            model.MaterialProperties = materialProperties(YoungsModulus=mProps.E, PoissonsRatio=mProps.nu);

            fprintf("\nGenerating adaptive mesh...\n");
            model = generateMesh(model, Hmax=partLength / 18);
            msh = model.Mesh;

            % Compute exact surface area of loaded face from tetrahedral boundary triangles
            faceNodes = findNodes(msh, "region", "Face", loadedFace);
            elemNodes = msh.Elements(1:4, :);
            faceNodeMask = ismember(elemNodes, faceNodes);
            tetFaces = [1 2 3; 1 2 4; 1 3 4; 2 3 4];
            endFaceArea = 0;
            for i = 1:4
                triMask = all(faceNodeMask(tetFaces(i,:), :), 1);
                tris = elemNodes(tetFaces(i,:), triMask);
                crossProd = cross(msh.Nodes(:, tris(2,:)) - msh.Nodes(:, tris(1,:)), ...
                                  msh.Nodes(:, tris(3,:)) - msh.Nodes(:, tris(1,:)), 1);
                endFaceArea = endFaceArea + sum(0.5 * vecnorm(crossProd, 2, 1));
            end

            model.FaceBC(fixedFace) = faceBC(Constraint="fixed");
            model.FaceLoad(loadedFace) = faceLoad(SurfaceTraction=(F / endFaceArea) * forceDir);

            fprintf("Solving simulation...\n");
            R = solve(model);

            % --- A5. Extract 2D Deflection Curve ---
            faceCoords = msh.Nodes(:, faceNodes);
            [~, spanAxis] = max(max(faceCoords, [], 2) - min(faceCoords, [], 2));
            axisNames = ["X", "Y", "Z"];
            [sSorted, sortIdx] = sort(faceCoords(spanAxis, :));
            allSorted = faceCoords(:, sortIdx);

            numPts = 60;
            sBins = linspace(min(sSorted), max(sSorted), numPts);
            xq = []; yq = []; zq = []; sq = [];
            for k = 1:numPts-1
                inBin = (sSorted >= sBins(k)) & (sSorted <= sBins(k+1));
                if any(inBin)
                    sq(end+1) = mean(sSorted(inBin));
                    xq(end+1) = mean(allSorted(1, inBin));
                    yq(end+1) = mean(allSorted(2, inBin));
                    zq(end+1) = mean(allSorted(3, inBin));
                end
            end

            dispLine = interpolateDisplacement(R, xq, yq, zq);
            dispMatrix = [dispLine.ux, dispLine.uy, dispLine.uz];
            deflection_mm = -abs((dispMatrix * forceDir') * 1000);
            dist_mm = ((sq - min(sq)) * 1000);
            dist_mm = dist_mm(:)';
            deflection_mm = deflection_mm(:)';
            [minDefl, maxIdx] = min(deflection_mm);

            % --- A6. Combined Dashboard: 2D Curve + 4 High-Contrast Snapshots ---
            maxDisp = max(vecnorm([R.Displacement.ux, R.Displacement.uy, R.Displacement.uz], 2, 2));
            autoScale = (0.35 * partLength) / maxDisp;
            peakStressMPa = R.VonMisesStress / 1e6;
            maxStress = max(peakStressMPa);
            sortedStress = sort(peakStressMPa);
            colorCap = max(sortedStress(round(0.96 * length(sortedStress))), 1e-3);

            if abs(forceDir(1)) > 0
                bestView = [-15, 35];
            elseif abs(forceDir(2)) > 0
                bestView = [-75, 25];
            else
                bestView = [-35, 15];
            end

            pad = 0.35 * partLength;
            xBounds = [min(msh.Nodes(1,:)) - pad, max(msh.Nodes(1,:)) + pad];
            yBounds = [min(msh.Nodes(2,:)) - pad, max(msh.Nodes(2,:)) + pad];
            zBounds = [min(msh.Nodes(3,:)) - pad, max(msh.Nodes(3,:)) + pad];

            figure("Name", "FEA Presentation Dashboard", "Color", "k", "Position", [80 50 1300 800]);
            tl = tiledlayout(2, 4, "TileSpacing", "compact", "Padding", "compact");
            title(tl, sprintf("Structural Bending Analysis: %s (%s | %g N Peak Load)", ...
                strrep(fileName, "_", " "), matName, F), "FontSize", 15, "FontWeight", "bold");

            axTop = nexttile(1, [1 4]);
            hold(axTop, "on");
            snapFracs = [0.00, 0.33, 0.67, 1.00];
            snapColors = [0.45 0.45 0.45; 0.20 0.60 0.85; 0.95 0.55 0.10; 0.85 0.10 0.10];
            snapNames = ["Snapshot 1: 0% Load (Resting)", "Snapshot 2: 33% Load", ...
                         "Snapshot 3: 67% Load", "Snapshot 4: 100% Peak Load"];

            fill(axTop, [dist_mm, fliplr(dist_mm)], [zeros(size(dist_mm)), fliplr(deflection_mm)], ...
                [0.95 0.35 0.35], "FaceAlpha", 0.15, "EdgeColor", "none", "DisplayName", "Bending Displacement Zone");
            for s = 1:4
                curveY = deflection_mm * snapFracs(s);
                lineStyle = "-";
                if s == 1, lineStyle = "--"; end
                plot(axTop, dist_mm, curveY, lineStyle, "Color", snapColors(s, :), "LineWidth", 2.5, ...
                    "DisplayName", sprintf("%s (%.0f N)", snapNames(s), F * snapFracs(s)));
                plot(axTop, dist_mm(maxIdx), curveY(maxIdx), "o", "MarkerFaceColor", snapColors(s, :), ...
                    "MarkerEdgeColor", "k", "MarkerSize", 7, "HandleVisibility", "off");
            end
            grid(axTop, "on");
            axTop.FontSize = 10.5;
            ylim(axTop, [minDefl * 1.35, abs(minDefl) * 0.25 + 1e-4]);
            xlabel(sprintf("Position Across Loaded Face (%s-Axis, mm)", axisNames(spanAxis)), "FontWeight", "bold");
            ylabel("Surface Deflection (mm)", "FontWeight", "bold");
            title(axTop, "2D Cross-Section Bending Progression Across 4 Load Snapshots", "FontSize", 12);
            legend(axTop, "Location", "southwest", "FontSize", 9.5);
            hold(axTop, "off");

            fprintf("Rendering 4 high-contrast snapshots...\n");
            for s = 1:4
                axSnap = nexttile(4 + s);
                loadFrac = snapFracs(s);
                pdegplot(gm, FaceAlpha=0.14);
                hold(axSnap, "on");
                pdeplot3D(R.Mesh, ColorMapData=peakStressMPa * loadFrac, ...
                    Deformation=R.Displacement, DeformationScaleFactor=autoScale * loadFrac);
                colormap(axSnap, "jet");
                clim(axSnap, [0 colorCap]);
                colorbar(axSnap, "off");
                xlim(xBounds); ylim(yBounds); zlim(zBounds);
                view(axSnap, bestView);
                axis(axSnap, "off");
                title(axSnap, {sprintf("Snapshot %d: %.0f%% Load", s, loadFrac*100), ...
                               sprintf("%.0f N | Max Flex: %.3f mm", F*loadFrac, maxDisp*1000*loadFrac)}, ...
                               "FontSize", 10.5, "Color", snapColors(s, :));
            end

            cb = colorbar(nexttile(8));
            cb.Layout.Tile = "east";
            cb.Label.String = "Material Stress (MPa) — Blue: Low | Red: High Concentration";
            cb.Label.FontWeight = "bold";
            cb.Label.FontSize = 11;

            fprintf("\n=== PRESENTATION SUMMARY ===\n");
            fprintf("Part File:          %s\n", fileName);
            fprintf("Material:           %s\n", matName);
            fprintf("Max Deflection:     %.4f mm\n", maxDisp * 1000);
            fprintf("Peak Stress:        %.2f MPa\n", maxStress);
        end

    % =====================================================================
    % BRANCH B: 3D FEA SIMULATION (THERMAL & STRUCTURAL WITH PDF EXPORT)
    % =====================================================================
    else
        simOperation = promptChoice('Select simulation operation — Thermal or Structural? (thermal/structural): ', ...
            {["thermal", "t"], ["structural", "s"]}, ["thermal", "structural"], '[Error] Please enter "thermal" or "structural".\n');

        % -----------------------------------------------------------------
        % 3D PATHWAY 1: THERMAL FEA SIMULATION
        % -----------------------------------------------------------------
        if simOperation == "thermal"
            fprintf('\n--- THERMAL FEA SIMULATION — RUN #%d ---\n', runCount);
            analysisMode = promptChoice('Select analysis type — Multi-Layer Beam or Custom Shape? (beam/custom): ', ...
                {["beam", "b", "rigid beam"], ["custom", "c", "custom shape"]}, ["beam", "custom"], '[Error] Please enter "beam" or "custom".\n');

            figMain = figure(1);
            set(figMain, 'Name', sprintf('Thermal FEA Analysis — Run #%d (%s)', runCount, upper(analysisMode)), ...
                'Position', [80, 80, 1340, 680]);
            tabGroup = uitabgroup(figMain);
            tab1 = uitab(tabGroup, 'Title', '1. Setup & Material Assignment');
            tab2 = uitab(tabGroup, 'Title', '2. Thermal Deflection Results');
            tabGroup.SelectedTab = tab1;

            if analysisMode == "beam"
                fileName = 'MultiLayer_Beam_Parametric';
                fprintf('\n--- 1. Multi-Layer Beam Configuration ---\n');
                numLayers = promptPositiveInt('Enter the number of layers in the beam (e.g., 2, 3, 4): ');

                fprintf('\n--- 2. Geometry Dimensions (in meters) ---\n');
                L = -1; W = -1;
                while L <= 0 || W <= 0
                    L = input('Enter Beam Length L [e.g., 0.1]: ');
                    W = input('Enter Beam Width W  [e.g., 5e-3]: ');
                    if L <= 0 || W <= 0
                        fprintf('[Error] Length and Width must be positive numbers (> 0). Try again.\n\n');
                    end
                end

                validH = false;
                while ~validH
                    hInput = input(sprintf('Enter Layer Height H (single value for equal layers, or 1x%d vector bottom-to-top) [e.g., 1e-3]: ', numLayers));
                    if isscalar(hInput) && hInput > 0
                        layerHeights = repmat(hInput, 1, numLayers);
                        validH = true;
                    elseif isvector(hInput) && length(hInput) == numLayers && all(hInput > 0)
                        layerHeights = reshape(hInput, 1, numLayers);
                        validH = true;
                    else
                        fprintf('[Error] Enter a positive scalar or a vector of %d positive heights.\n', numLayers);
                    end
                end

                totalH = sum(layerHeights);
                zOffsets = [0, cumsum(layerHeights(1:end-1))];
                trueDims_mm = [L, W, totalH] * 1000;
                unitLabel = 'm';
                bondedPairs = [(1:numLayers-1)', (2:numLayers)'];

                fprintf('\n--- 3. Layer Material Assignment (Bottom Layer 1 to Top Layer %d) ---\n', numLayers);
                layerMats = struct('Name', {}, 'E', {}, 'nu', {}, 'CTE', {});
                for k = 1:numLayers
                    posTag = "Middle";
                    if numLayers == 1, posTag = "Single";
                    elseif k == 1, posTag = "Bottom";
                    elseif k == numLayers, posTag = "Top";
                    end
                    promptStr = sprintf('Select Material for Layer %d (%s, H = %g m) [e.g., Invar]: ', k, posTag, layerHeights(k));
                    [mName, mProps] = promptMaterialChoice(materials, validMaterialNames, promptStr, true);
                    layerMats(k).Name = mName; layerMats(k).E = mProps.E;
                    layerMats(k).nu = mProps.nu; layerMats(k).CTE = mProps.CTE;
                end

                fprintf('\n--- 4. Thermal Loading Conditions (°C) ---\n');
                T_ref = input('Enter No Deflection Temperature (T_ref) [e.g., 25]: ');
                T_op  = input('Enter Operating Temperature (T_op)  [e.g., 125]: ');
                Hmax  = min(layerHeights) * input('\nEnter Hmax scaling factor (e.g., 0.1 to 1 for Mesh Precision): ');

                fprintf('\n[Status] Building %d-Layer Beam Geometry...\n', numLayers);
                gm = multicuboid(L, W, layerHeights, Zoffset=zOffsets);
                zCenters = zOffsets + layerHeights / 2;
                leftFacePts = [-repmat(L/2, numLayers, 1), zeros(numLayers, 1), zCenters(:)];
                fixedBeamFaces = unique(double(nearestFace(gm, leftFacePts)))';

                origGhostV = [-L/2,-W/2,0; L/2,-W/2,0; L/2,W/2,0; -L/2,W/2,0; ...
                              -L/2,-W/2,totalH; L/2,-W/2,totalH; L/2,W/2,totalH; -L/2,W/2,totalH];
                origGhostF = [1 2 3; 1 3 4; 5 6 7; 5 7 8; 1 2 6; 1 6 5; ...
                              2 3 7; 2 7 6; 3 4 8; 3 8 7; 4 1 5; 4 5 8];

                tloSetup = tiledlayout(tab1, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
                axCell = nexttile(tloSetup, 1); axes(axCell);
                pdegplot(gm, CellLabels='on'); view([0 0]);
                stackTitleParts = arrayfun(@(k) sprintf('L%d:%s', k, layerMats(k).Name), 1:numLayers, 'UniformOutput', false);
                title(axCell, sprintf('Layers (Bottom->Top): %s', strjoin(stackTitleParts, ' | ')));

                axFace = nexttile(tloSetup, 2); axes(axFace);
                pdegplot(gm, FaceLabels='on', FaceAlpha=0.25);
                axis([-L/2 -L/3 -W/2 W/2 0 totalH]); view([40 15]);
                title(axFace, sprintf('Fixed Support Faces [%s] Zoom View', num2str(fixedBeamFaces)));
                drawnow;

                model = femodel(AnalysisType='structuralStatic', Geometry=gm);
                for k = 1:numLayers
                    model.MaterialProperties(k) = materialProperties( ...
                        YoungsModulus=layerMats(k).E, PoissonsRatio=layerMats(k).nu, CTE=layerMats(k).CTE);
                end
                model.FaceBC(fixedBeamFaces) = faceBC(Constraint='fixed');
                model.CellLoad = cellLoad(Temperature=T_op);
                model.ReferenceTemperature = T_ref;
                model = generateMesh(model, Hmax=Hmax);
                R = solve(model);

                % Generalized Multi-Layer Euler-Bernoulli Analytical Validation
                dT = T_op - T_ref;
                PDEToolbox_Deflection = max(R.Displacement.uz);
                if numLayers == 1
                    deflectionAnalytical = 0;
                else
                    zBot = zOffsets; zTop = zOffsets + layerHeights;
                    A_ext = 0; B_coup = 0; D_bend = 0; N_th = 0; M_th = 0;
                    for k = 1:numLayers
                        Ek = layerMats(k).E; ak = layerMats(k).CTE;
                        A_ext  = A_ext  + Ek * (zTop(k) - zBot(k));
                        B_coup = B_coup + 0.5 * Ek * (zTop(k)^2 - zBot(k)^2);
                        D_bend = D_bend + (1/3) * Ek * (zTop(k)^3 - zBot(k)^3);
                        N_th   = N_th   + Ek * ak * dT * (zTop(k) - zBot(k));
                        M_th   = M_th   + 0.5 * Ek * ak * dT * (zTop(k)^2 - zBot(k)^2);
                    end
                    eps_kappa = [A_ext, B_coup; B_coup, D_bend] \ [N_th; M_th];
                    deflectionAnalytical = 0.5 * eps_kappa(2) * L^2;
                end

                percentError = 0;
                if abs(PDEToolbox_Deflection) > 1e-15 && abs(deflectionAnalytical) > 1e-15
                    percentError = 100 * (PDEToolbox_Deflection - deflectionAnalytical) / PDEToolbox_Deflection;
                end

                beamResults = table(PDEToolbox_Deflection, deflectionAnalytical, percentError, ...
                    'VariableNames', {'PDEToolbox_m', 'Analytical_m', 'PercentageError'});
                disp(beamResults);

                layerLines = arrayfun(@(k) sprintf("   Layer %d (%s, H=%.2f mm): CTE = %.2e 1/C", ...
                    k, layerMats(k).Name, layerHeights(k)*1000, layerMats(k).CTE), (1:numLayers)');
                matSummaryLines = [
                    layerLines
                    sprintf("   Analytical Z-Deflection: %.4f mm", deflectionAnalytical * 1000)
                    sprintf("   FEA Max Z-Deflection:    %.4f mm (Err: %.2f%%)", PDEToolbox_Deflection * 1000, percentError)
                ];
                bcSummaryStr = sprintf('Fixed End Faces [%s] | Unified %d-Layer Stack', num2str(fixedBeamFaces), numLayers);
                titleLabel = sprintf('%d-Layer Beam (%s)', numLayers, strjoin(unique({layerMats.Name}, 'stable'), '-'));

            else
                % Custom STL Multi-Material Thermal Analysis
                [model, fileName, V, F, trueDims_mm, unitLabel, canceled] = loadAndScaleSTL(false, false);
                if canceled
                    if runCount == 1, error('No STL file selected. Execution stopped.');
                    else, disp('Upload canceled. Proceeding to generate PDF report...'); break;
                    end
                end
                origGhostV = V; origGhostF = F;
                numCells = model.Geometry.NumCells;
                fprintf('Scaled Geometry: %.2f x %.2f x %.2f mm (%d Solid Body/Cell(s))\n\n', ...
                    trueDims_mm(1), trueDims_mm(2), trueDims_mm(3), numCells);

                numMats = promptPositiveInt('Enter the number of materials used in this assembly (e.g., 1, 2, 3): ');
                assignedMats = struct('Name', {}, 'E', {}, 'nu', {}, 'CTE', {});
                for m = 1:numMats
                    promptStr = sprintf('Select Material #%d [Copper, Invar, Aluminum, Steel, Titanium, or Custom]: ', m);
                    [mName, mProps] = promptMaterialChoice(materials, validMaterialNames, promptStr, true);
                    assignedMats(m).Name = mName; assignedMats(m).E = mProps.E;
                    assignedMats(m).nu = mProps.nu; assignedMats(m).CTE = mProps.CTE;
                end

                triCenters = (V(F(:,1),:) + V(F(:,2),:) + V(F(:,3),:)) / 3;
                triFaceIDs = double(nearestFace(model.Geometry, triCenters));
                triFaceIDs = triFaceIDs(:);

                faceToCell = ones(max(triFaceIDs), 1);
                for c = 1:numCells
                    faceToCell(cellFaces(model.Geometry, c)) = c;
                end
                triCellIDs = faceToCell(triFaceIDs);
                matPalette = lines(max(numMats, 6));

                axSelect = setupInteractiveAxes(tab1, F, V, triCellIDs, lines(max(numCells, 2)));
                hPatch = findobj(axSelect, 'Type', 'patch');

                figMain.UserData = struct('Mode', "thermal", 'SelectAxes', axSelect, 'PatchHandle', hPatch, ...
                    'TriFaceIDs', triFaceIDs, 'TriCellIDs', triCellIDs, 'BodyMaterialMap', ones(1, numCells), ...
                    'BondedPairs', zeros(0, 2), 'PendingBondBody', [], 'FixedFaces', [], 'LoadFaces', [], ...
                    'MatPalette', matPalette, 'ActiveMatIdx', 1, 'Step', "material", 'DoneCurrentStep', false);

                hPatch.ButtonDownFcn = @(src, event) onMeshClick(figMain, event);
                figMain.KeyPressFcn = @(src, event) onKeyFinishStep(figMain, event);

                if numMats == 1
                    updateThermalColors(figMain);
                else
                    for m = 1:numMats
                        figMain.UserData.ActiveMatIdx = m;
                        figMain.UserData.DoneCurrentStep = false;
                        updateThermalColors(figMain);
                        title(axSelect, {sprintf('MATERIAL ASSIGNMENT (%d/%d): Click body/faces for Material #%d (%s)', ...
                            m, numMats, m, assignedMats(m).Name), 'Press ENTER when done'});
                        waitForStep(figMain);
                    end
                end
                bodyMaterialMap = figMain.UserData.BodyMaterialMap;

                if numCells > 1
                    figMain.UserData.Step = "bond";
                    figMain.UserData.DoneCurrentStep = false;
                    updateThermalColors(figMain);
                    title(axSelect, {sprintf('CONNECTED BODIES (%d Bodies): Click pairs of bodies to UNIFY', numCells), ...
                        'Click Body A then Body B (or press ENTER immediately if unconnected)'});
                    waitForStep(figMain);
                end
                bondedPairs = figMain.UserData.BondedPairs;

                figMain.UserData.Step = "fixed";
                figMain.UserData.DoneCurrentStep = false;
                updateThermalColors(figMain);
                title(axSelect, {'OPTIONAL ANCHOR STEP: Click FIXED wall(s) in Blue', 'Press ENTER to continue'});
                waitForStep(figMain);
                fixedFaces = figMain.UserData.FixedFaces;

                bondSummaryStr = 'None (Independent Bodies)';
                if ~isempty(bondedPairs)
                    pairStrs = arrayfun(@(r) sprintf('[%d-%d]', bondedPairs(r,1), bondedPairs(r,2)), 1:size(bondedPairs,1), 'UniformOutput', false);
                    bondSummaryStr = strjoin(pairStrs, ', ');
                end
                drawnow;

                fprintf('\n--- Thermal Loading Conditions (°C) ---\n');
                T_ref = input('Enter Initial / No-Deflection Temperature (T_ref) [e.g., 25]: ');
                T_op  = input('Enter Working / Operating Temperature (T_op)    [e.g., 125]: ');

                for c = 1:numCells
                    mIdx = bodyMaterialMap(c);
                    model.MaterialProperties(c) = materialProperties( ...
                        YoungsModulus=assignedMats(mIdx).E, PoissonsRatio=assignedMats(mIdx).nu, CTE=assignedMats(mIdx).CTE);
                end

                coupledPairsCount = 0;
                if numCells > 1 && ~isempty(bondedPairs)
                    coupledPairsCount = unifyConnectedBodyPairs(model, bondedPairs, V, F, triFaceIDs);
                end

                if ~isempty(fixedFaces)
                    model.FaceBC(fixedFaces) = faceBC(Constraint='fixed');
                else
                    warning('No fixed face selected. Applying minimal vertex stabilization for free thermal expansion.');
                    model.VertexBC(1) = vertexBC(Constraint='fixed');
                end

                model.CellLoad = cellLoad(Temperature=T_op);
                model.ReferenceTemperature = T_ref;
                model = generateMeshWithFallback(model, max(range(V)));
                R = solve(model);

                matSummaryLines = arrayfun(@(m) sprintf("   Mat #%d (%s): Bodies [%s] | CTE=%.2e 1/C", ...
                    m, assignedMats(m).Name, num2str(find(bodyMaterialMap == m)), assignedMats(m).CTE), (1:numMats)');
                if isempty(fixedFaces)
                    bcSummaryStr = sprintf('Free Expansion (V1) | Unified Pairs: %s (%d interfaces)', bondSummaryStr, coupledPairsCount);
                else
                    bcSummaryStr = sprintf('Fixed Faces: [%s] | Unified Pairs: %s (%d interfaces)', num2str(fixedFaces), bondSummaryStr, coupledPairsCount);
                end
                titleLabel = sprintf('%s (%d-Material Assembly)', fileName, numMats);
            end

            % Compute Thermal Metrics & Populate Tab 2
            [uTotal_mm, maxDeflection_m, maxDeflection_mm, peakVec_mm, peakAxis_mm, defDir] = extractDisplacementMetrics(R);
            movementDesc = describeMovement(peakVec_mm, maxDeflection_mm, []);
            [collisionDetected, collisionReportStr, minClearance_mm] = checkThermalCollision(R, model, bondedPairs);

            bboxSize_m = max(trueDims_mm) / 1000;
            deformScale = 1;
            if maxDeflection_m > 0, deformScale = (0.18 * bboxSize_m) / maxDeflection_m; end

            axDisp = axes('Parent', tab2); axes(axDisp);
            pdeplot3D(R.Mesh, ColorMapData=uTotal_mm, Deformation=R.Displacement, DeformationScaleFactor=deformScale);
            hold(axDisp, 'on');
            patch('Parent', axDisp, 'Faces', origGhostF, 'Vertices', origGhostV, ...
                'FaceColor', [0.75 0.78 0.82], 'FaceAlpha', 0.14, 'EdgeColor', 'none', ...
                'FaceLighting', 'gouraud', 'PickableParts', 'none');
            colormap(axDisp, 'jet');
            cb = colorbar(axDisp); cb.Label.String = 'Total Thermal Deflection (mm)';
            title(axDisp, {sprintf('Thermal Deflection of %s (dT = %+.1f °C) — Translucent Shell = Original STL', titleLabel, T_op - T_ref), ...
                           sprintf('Max Deflection: %.4f mm | %s | Collision: %s (Scale: %.1fx)', ...
                           maxDeflection_mm, movementDesc, collisionReportStr, deformScale)});
            tabGroup.SelectedTab = tab2; drawnow;

            fprintf('\n============================================================\n');
            fprintf('RUN #%d THERMAL SUMMARY: %s\n', runCount, titleLabel);
            fprintf('============================================================\n');
            fprintf('Dimensions: %.2f x %.2f x %.2f mm (Export Unit: %s)\n', trueDims_mm(1), trueDims_mm(2), trueDims_mm(3), unitLabel);
            fprintf('Temperatures: T_ref = %.2f °C -> T_op = %.2f °C (dT = %+.2f °C)\n', T_ref, T_op, T_op - T_ref);
            fprintf('%s\n', matSummaryLines);
            fprintf('Boundary Conditions: %s\n', bcSummaryStr);
            fprintf('Max Total Thermal Deflection: %.4f mm (%s)\n', maxDeflection_mm, movementDesc);
            fprintf('Peak Axis Components: |dX|=%.4f mm, |dY|=%.4f mm, |dZ|=%.4f mm\n', peakAxis_mm(1), peakAxis_mm(2), peakAxis_mm(3));
            fprintf('Thermal Collision Check: %s\n', collisionReportStr);
            fprintf('============================================================\n');

            [imgTab1, imgTab2] = captureTabSnapshots(tabGroup, {tab1, tab2}, sprintf('thermal_run%d', runCount));
            newRun = struct('SimType', "THERMAL", 'RunNumber', runCount, 'TitleLabel', titleLabel, ...
                'FileName', fileName, 'AnalysisMode', upper(analysisMode), 'UnitLabel', unitLabel, ...
                'TrueDims_mm', trueDims_mm, 'T_ref', T_ref, 'T_op', T_op, 'dT', T_op - T_ref, ...
                'MatSummaryLines', {matSummaryLines}, 'BCSummary', bcSummaryStr, 'MaxDeflection_mm', maxDeflection_mm, ...
                'PeakVec_mm', peakVec_mm, 'DefDir', defDir, 'MovementDesc', movementDesc, 'PeakAxis_mm', peakAxis_mm, ...
                'CollisionDetected', collisionDetected, 'CollisionReport', collisionReportStr, ...
                'MinClearance_mm', minClearance_mm, 'ImgTab1', imgTab1, 'ImgTab2', imgTab2, 'ImgTab3', "", ...
                'MatName', "", 'E', 0, 'Nu', 0, 'Yield_MPa', 0, 'FixedFaces', "", 'LoadFaces', "", ...
                'ForceVec_N', [0 0 0], 'TotalForce_N', 0, 'TractionVec_Pa', [0 0 0], 'ForceDir', [0 0 0], ...
                'RobustStress_MPa', 0, 'MaxStress_MPa', 0, 'SafetyVerdict', "");
            simHistory = [simHistory, newRun];

        % -----------------------------------------------------------------
        % 3D PATHWAY 2: STRUCTURAL FEA SIMULATION
        % -----------------------------------------------------------------
        else
            fprintf("\n--- STRUCTURAL FEA SIMULATION — RUN #%d ---\n", runCount);
            [model, fileName, V, F, trueDims_mm, unitLabel, canceled] = loadAndScaleSTL(false, false);
            if canceled
                if runCount == 1, error("No STL file selected. Execution stopped.");
                else, disp("Upload canceled. Proceeding to generate PDF report..."); break;
                end
            end
            fprintf("Scaled Geometry: %.2f mm x %.2f mm x %.2f mm\n\n", trueDims_mm(1), trueDims_mm(2), trueDims_mm(3));

            [matName, mProps] = promptMaterialChoice(materials, validMaterialNames, ...
                "Enter material (Steel, Aluminum, Titanium, Copper, Invar, or Custom): ", false);
            model.MaterialProperties = materialProperties( ...
                YoungsModulus=mProps.E, PoissonsRatio=mProps.nu, MassDensity=mProps.rho);

            v1 = V(F(:,1), :); v2 = V(F(:,2), :); v3 = V(F(:,3), :);
            triCenters = (v1 + v2 + v3) / 3;
            triAreas = 0.5 * vecnorm(cross(v2 - v1, v3 - v1, 2), 2, 2);
            triFaceIDs = double(nearestFace(model.Geometry, triCenters));
            triFaceIDs = triFaceIDs(:);

            figMain = figure(1);
            set(figMain, "Name", sprintf("FEA Structural Analysis — %s (Run #%d)", fileName, runCount), ...
                "Position", [80, 80, 1340, 680]);
            tabGroup = uitabgroup(figMain);
            tab1 = uitab(tabGroup, "Title", "1. Boundary & Load Setup");
            tab2 = uitab(tabGroup, "Title", "2. Force Vector (Hollow View)");
            tab3 = uitab(tabGroup, "Title", "3. Displacement & Stress");
            tabGroup.SelectedTab = tab1;

            axSelect = setupInteractiveAxes(tab1, F, V, triFaceIDs, lines(max(triFaceIDs)));
            title(axSelect, {"STEP 1: CLICK one or more FIXED (anchored) walls (Blue)", ...
                             "Press ENTER in this figure window when done selecting fixed walls"});
            hPatch = findobj(axSelect, 'Type', 'patch');

            figMain.UserData = struct('Mode', "structural", 'Step', "fixed", 'FixedFaces', [], 'LoadFaces', [], ...
                'TriFaceIDs', triFaceIDs, 'TriCellIDs', [], 'BodyMaterialMap', [], 'BondedPairs', [], ...
                'PendingBondBody', [], 'MatPalette', [], 'ActiveMatIdx', 1, 'PatchHandle', hPatch, ...
                'SelectAxes', axSelect, 'DoneCurrentStep', false);

            hPatch.ButtonDownFcn = @(src, event) onMeshClick(figMain, event);
            figMain.KeyPressFcn = @(src, event) onKeyFinishStep(figMain, event);

            disp("STEP 1: Click FIXED wall(s) in Tab 1, then press ENTER...");
            waitForStep(figMain);
            fixedFaces = figMain.UserData.FixedFaces;

            figMain.UserData.Step = "load";
            figMain.UserData.DoneCurrentStep = false;
            title(axSelect, {"STEP 2: CLICK one or more walls where FORCE is applied (Red)", ...
                             "Press ENTER in this figure window when done selecting force walls"});
            disp("STEP 2: Click FORCE wall(s) in Tab 1, then press ENTER...");
            waitForStep(figMain);
            loadFaces = figMain.UserData.LoadFaces;

            title(axSelect, sprintf("Selection Complete — Fixed: [%s] (Blue) | Loaded: [%s] (Red)", ...
                num2str(fixedFaces), num2str(loadFaces)));

            isLoadTri = ismember(triFaceIDs, loadFaces);
            loadArea_m2 = sum(triAreas(isLoadTri));
            loadCenter_mm = mean(triCenters(isLoadTri, :), 1) * 1000;

            loadMode = promptChoice("Enter load as Total Force in Newtons (N) or Pressure in Pascals (Pa)? (N/Pa) [default: N]: ", ...
                {["", "n", "newtons"], ["pa", "pascals"]}, ["N", "Pa"], "Please enter 'N' or 'Pa'.\n");

            if loadMode == "N"
                fprintf("Enter Total External Force in Newtons (N) on Face(s) [%s]:\n", num2str(loadFaces));
                forceVec_N = [input("  Fx (N): "), input("  Fy (N): "), input("  Fz (N): ")];
                tractionVec_Pa = forceVec_N / loadArea_m2;
            else
                fprintf("Enter Surface Traction / Pressure in Pascals (Pa) on Face(s) [%s]:\n", num2str(loadFaces));
                tractionVec_Pa = [input("  Tx (Pa): "), input("  Ty (Pa): "), input("  Tz (Pa): ")];
                forceVec_N = tractionVec_Pa * loadArea_m2;
            end
            totalForce_N = norm(forceVec_N);

            % Populate Tab 2 Hollow Force Vector View
            axHollow = axes("Parent", tab2);
            hollowColors = repmat([0.75 0.78 0.82], size(F, 1), 1);
            hollowColors(ismember(triFaceIDs, fixedFaces), :) = repmat([0.15 0.45 0.95], sum(ismember(triFaceIDs, fixedFaces)), 1);
            hollowColors(ismember(triFaceIDs, loadFaces), :)  = repmat([0.95 0.30 0.30], sum(ismember(triFaceIDs, loadFaces)), 1);

            patch("Parent", axHollow, "Faces", F, "Vertices", V * 1000, ...
                "FaceVertexCData", hollowColors, "FaceColor", "flat", "FaceAlpha", 0.16, ...
                "EdgeColor", [0.35 0.35 0.35], "EdgeAlpha", 0.18);
            hold(axHollow, "on"); axis(axHollow, "equal"); grid(axHollow, "on"); view(axHollow, 30, 30);
            xlabel(axHollow, "X (mm)"); ylabel(axHollow, "Y (mm)"); zlabel(axHollow, "Z (mm)");

            if totalForce_N > 0
                arrowLen = 0.35 * max(trueDims_mm);
                fDir = forceVec_N / totalForce_N;
                quiver3(axHollow, loadCenter_mm(1), loadCenter_mm(2), loadCenter_mm(3), ...
                    fDir(1)*arrowLen, fDir(2)*arrowLen, fDir(3)*arrowLen, 0, ...
                    "Color", [0.90 0.05 0.05], "LineWidth", 3.5, "MaxHeadSize", 0.65);
                plot3(axHollow, loadCenter_mm(1), loadCenter_mm(2), loadCenter_mm(3), "ro", "MarkerFaceColor", "r", "MarkerSize", 6);
                title(axHollow, {sprintf("Hollow Geometry Force Vector View — Total Force: %.2f N", totalForce_N), ...
                                 sprintf("Vector: [%.2f, %.2f, %.2f] N", forceVec_N(1), forceVec_N(2), forceVec_N(3))});
            else
                title(axHollow, "Hollow Geometry Force Vector View — Zero External Force Applied (0 N)");
            end
            tabGroup.SelectedTab = tab2; drawnow;

            model.FaceBC(fixedFaces) = faceBC(Constraint="fixed");
            model.FaceLoad(loadFaces) = faceLoad(SurfaceTraction=tractionVec_Pa(:));
            model = generateMeshWithFallback(model, max(range(V)));
            result = solve(model);

            [uTotal_mm, maxDeflection_m, maxDeflection_mm, peakVec_mm, peakAxis_mm, ~] = extractDisplacementMetrics(result);
            movementDesc = describeMovement(peakVec_mm / 1000, maxDeflection_m, forceVec_N);

            stress_MPa = result.VonMisesStress / 1e6;
            maxStress_MPa = max(stress_MPa);
            yield_MPa = mProps.yieldStr / 1e6;
            robustPeakStress_MPa = prctile(stress_MPa, 98);
            fos = Inf;
            if robustPeakStress_MPa > 0, fos = yield_MPa / robustPeakStress_MPa; end

            if fos >= 2.0, safetyVerdict = sprintf("SAFE (FoS = %.2f >= 2.0)", fos);
            elseif fos >= 1.0, safetyVerdict = sprintf("MARGINAL / LOW SAFETY MARGIN (FoS = %.2f)", fos);
            else, safetyVerdict = sprintf("FAILURE WARNING: MATERIAL YIELDS (FoS = %.2f < 1.0)", fos);
            end

            bboxSize_m = max(range(V));
            deformScale = 1;
            if maxDeflection_m > 0, deformScale = min(500, (0.35 * bboxSize_m) / maxDeflection_m); end

            % Populate Tab 3
            tloResults = tiledlayout(tab3, 1, 2, "TileSpacing", "compact", "Padding", "compact");
            title(tloResults, sprintf("%s — Structural Results (%s | Force: %.1f N)", ...
                fileName, upper(matName), totalForce_N), "FontWeight", "bold", "FontSize", 12);

            axDisp = nexttile(tloResults, 1); axes(axDisp);
            pdeplot3D(result.Mesh, ColorMapData=uTotal_mm, Deformation=result.Displacement, DeformationScaleFactor=deformScale);
            colormap(axDisp, "jet");
            cb = colorbar(axDisp); cb.Label.String = "Total Displacement Magnitude (mm)";
            title(axDisp, {sprintf("%s — Total Displacement (%s)", fileName, upper(matName)), ...
                           sprintf("Movement: %s (Scale: %.1fx)", movementDesc, deformScale)});

            axStress = nexttile(tloResults, 2); axes(axStress);
            pdeplot3D(result.Mesh, ColorMapData=stress_MPa);
            colormap(axStress, "turbo");
            if robustPeakStress_MPa > min(stress_MPa), clim(axStress, [min(stress_MPa), robustPeakStress_MPa]); end
            cb2 = colorbar(axStress); cb2.Label.String = "von Mises Stress (MPa) [98th Percentile Cap]";
            title(axStress, {sprintf("%s — von Mises Stress (%s | Yield: %.0f MPa)", fileName, upper(matName), yield_MPa), ...
                             sprintf("Status: %s", safetyVerdict)});
            tabGroup.SelectedTab = tab3; drawnow;

            forceDir = [0 0 0];
            if totalForce_N > 0, forceDir = forceVec_N / totalForce_N; end

            fprintf("\n============================================================\n");
            fprintf("RUN #%d STRUCTURAL SUMMARY: %s\n", runCount, fileName);
            fprintf("============================================================\n");
            fprintf("Material: %s (E=%.3e Pa, nu=%.2f, Yield=%.1f MPa)\n", upper(matName), mProps.E, mProps.nu, yield_MPa);
            fprintf("Total Force: [%.2f, %.2f, %.2f] N (Mag: %.2f N)\n", forceVec_N(1), forceVec_N(2), forceVec_N(3), totalForce_N);
            fprintf("Max Displacement: %.4f mm (%s)\n", maxDeflection_mm, movementDesc);
            fprintf("98th-Pct Stress: %.2f MPa (Peak: %.2f MPa) -> %s\n", robustPeakStress_MPa, maxStress_MPa, safetyVerdict);
            fprintf("============================================================\n");

            [imgTab1, imgTab2, imgTab3] = captureTabSnapshots(tabGroup, {tab1, tab2, tab3}, sprintf('struct_run%d', runCount));
            newRun = struct('SimType', "STRUCTURAL", 'RunNumber', runCount, 'TitleLabel', "", ...
                'FileName', fileName, 'AnalysisMode', "", 'UnitLabel', unitLabel, 'TrueDims_mm', trueDims_mm, ...
                'T_ref', 0, 'T_op', 0, 'dT', 0, 'MatSummaryLines', {{}}, 'BCSummary', "", ...
                'MaxDeflection_mm', maxDeflection_mm, 'PeakVec_mm', [0 0 0], 'DefDir', [0 0 0], ...
                'MovementDesc', movementDesc, 'PeakAxis_mm', peakAxis_mm, 'CollisionDetected', false, ...
                'CollisionReport', "", 'MinClearance_mm', 0, 'ImgTab1', imgTab1, 'ImgTab2', imgTab2, 'ImgTab3', imgTab3, ...
                'MatName', upper(matName), 'E', mProps.E, 'Nu', mProps.nu, 'Yield_MPa', yield_MPa, ...
                'FixedFaces', num2str(fixedFaces), 'LoadFaces', num2str(loadFaces), 'ForceVec_N', forceVec_N, ...
                'TotalForce_N', totalForce_N, 'TractionVec_Pa', tractionVec_Pa, 'ForceDir', forceDir, ...
                'RobustStress_MPa', robustPeakStress_MPa, 'MaxStress_MPa', maxStress_MPa, 'SafetyVerdict', safetyVerdict);
            simHistory = [simHistory, newRun];
        end
    end

    %% 3. Prompt User to Run Another Simulation
    againChoice = promptChoice('\nDo you want to run another simulation (2D, 3D Thermal, or 3D Structural)? (yes/no): ', ...
        {["yes", "y"], ["no", "n"]}, ["yes", "no"], 'Please enter "yes" or "no".\n');
    runAgain = (againChoice == "yes");
end

%% 4. Consolidated Multi-Run PDF Report Generator
if ~isempty(simHistory)
    pdfFileName = fullfile(pwd, 'Unified_FEA_Simulation_Summary.pdf');
    if isfile(pdfFileName), delete(pdfFileName); end

    fprintf('\nGenerating organized PDF summary report: %s ...\n', pdfFileName);
    reportDate = string(datetime('now', 'Format', 'MMMM d, yyyy HH:mm'));

    for k = 1:length(simHistory)
        s = simHistory(k);
        if s.SimType == "THERMAL"
            leftCol = [
                "1. GEOMETRY & MATERIAL ASSIGNMENT"
                sprintf("   Physical Size: %.2f x %.2f x %.2f mm", s.TrueDims_mm(1), s.TrueDims_mm(2), s.TrueDims_mm(3))
                sprintf("   Boundary Setup: %s", s.BCSummary)
                ""
                "2. ASSIGNED MATERIALS"
                s.MatSummaryLines
            ];
            rightCol = [
                "3. THERMAL LOADING CONDITIONS"
                sprintf("   Initial Temp (T_ref): %.2f °C", s.T_ref)
                sprintf("   Working Temp (T_op):  %.2f °C", s.T_op)
                sprintf("   Temperature Delta:    %+.2f °C", s.dT)
                ""
                "4. THERMAL DEFLECTION & COLLISION RESULTS"
                sprintf("   Max Total Deflection: %.4f mm", s.MaxDeflection_mm)
                sprintf("   Peak Vector: [%.4f, %.4f, %.4f] mm", s.PeakVec_mm(1), s.PeakVec_mm(2), s.PeakVec_mm(3))
                sprintf("   Unit Direction: [%.4f, %.4f, %.4f]", s.DefDir(1), s.DefDir(2), s.DefDir(3))
                sprintf("   Peak |dX|: %.4f mm | |dY|: %.4f mm | |dZ|: %.4f mm", s.PeakAxis_mm(1), s.PeakAxis_mm(2), s.PeakAxis_mm(3))
                sprintf("   Dominant Motion: %s", s.MovementDesc)
                ""
                "5. THERMAL COLLISION STATUS"
                sprintf("   %s", s.CollisionReport)
            ];
            appendSummaryPage(pdfFileName, sprintf('THERMAL FEA SIMULATION REPORT — RUN #%d (%s)', s.RunNumber, s.AnalysisMode), ...
                sprintf('Model: %s   |   Generated: %s', s.TitleLabel, reportDate), leftCol, rightCol, ...
                s.ImgTab1, 'Figure 1: Geometry Setup, Material Assignment & Boundary Constraints');

            appendFullImagePage(pdfFileName, sprintf('RUN #%d — COLOR-GRAPHED THERMAL DEFLECTION & GHOST ORIGINAL OVERLAY', s.RunNumber), ...
                sprintf('Model: %s   |   Max Deflection: %.4f mm   |   Collision: %s', s.TitleLabel, s.MaxDeflection_mm, s.CollisionReport), s.ImgTab2);

            if isfile(s.ImgTab1), delete(s.ImgTab1); end
            if isfile(s.ImgTab2), delete(s.ImgTab2); end
        else
            leftCol = [
                "1. GEOMETRY & MATERIAL PROPERTIES"
                sprintf("   Export Units: %s (%.1f x %.1f x %.1f mm)", s.UnitLabel, s.TrueDims_mm(1), s.TrueDims_mm(2), s.TrueDims_mm(3))
                sprintf("   Material: %s", s.MatName)
                sprintf("   Young's Modulus (E): %.3e Pa", s.E)
                sprintf("   Poisson's Ratio (nu): %.2f", s.Nu)
                sprintf("   Yield Strength: %.1f MPa", s.Yield_MPa)
                ""
                "2. BOUNDARY CONDITIONS & EXTERNAL LOAD"
                sprintf("   Fixed Support Faces (Blue): [%s]", s.FixedFaces)
                sprintf("   Loaded Faces (Red): [%s]", s.LoadFaces)
                sprintf("   Force Vector: [%.2f, %.2f, %.2f] N", s.ForceVec_N(1), s.ForceVec_N(2), s.ForceVec_N(3))
                sprintf("   Total Force Magnitude: %.2f N", s.TotalForce_N)
                sprintf("   Equivalent Traction: [%.2e, %.2e, %.2e] Pa", s.TractionVec_Pa(1), s.TractionVec_Pa(2), s.TractionVec_Pa(3))
                sprintf("   Unit Direction: [%.4f, %.4f, %.4f]", s.ForceDir(1), s.ForceDir(2), s.ForceDir(3))
            ];
            rightCol = [
                "3. DEFLECTION & MOVEMENT RESULTS"
                sprintf("   Max Total Displacement: %.4f mm", s.MaxDeflection_mm)
                sprintf("   Peak |dX|: %.4f mm", s.PeakAxis_mm(1))
                sprintf("   Peak |dY|: %.4f mm", s.PeakAxis_mm(2))
                sprintf("   Peak |dZ|: %.4f mm", s.PeakAxis_mm(3))
                sprintf("   Dominant Motion:")
                sprintf("     %s", s.MovementDesc)
                ""
                "4. STRESS & STRUCTURAL INTEGRITY"
                sprintf("   98th-Percentile Stress: %.2f MPa", s.RobustStress_MPa)
                sprintf("   Absolute Peak Stress: %.2f MPa", s.MaxStress_MPa)
                sprintf("   Material Yield Limit: %.1f MPa", s.Yield_MPa)
                ""
                "   ENGINEERING VERDICT:"
                sprintf("     %s", s.SafetyVerdict)
            ];
            appendSummaryPage(pdfFileName, sprintf("STRUCTURAL FEA SIMULATION REPORT — RUN #%d", s.RunNumber), ...
                sprintf("CAD File: %s   |   Generated: %s", s.FileName, reportDate), leftCol, rightCol, ...
                s.ImgTab1, "Figure 1: Boundary Conditions — Fixed Support (Blue) & Loaded Faces (Red)");

            appendFullImagePage(pdfFileName, sprintf("RUN #%d — APPLIED EXTERNAL FORCE VECTOR (HOLLOW GEOMETRY VIEW)", s.RunNumber), ...
                sprintf("CAD File: %s   |   Total Force: %.2f N   |   Vector: [%.2f, %.2f, %.2f] N", ...
                s.FileName, s.TotalForce_N, s.ForceVec_N(1), s.ForceVec_N(2), s.ForceVec_N(3)), s.ImgTab2);

            appendFullImagePage(pdfFileName, sprintf("RUN #%d — DISPLACEMENT & VON MISES STRESS RESULTS", s.RunNumber), ...
                sprintf("Material: %s   |   Max Deflection: %.4f mm   |   Verdict: %s", ...
                s.MatName, s.MaxDeflection_mm, s.SafetyVerdict), s.ImgTab3);

            if isfile(s.ImgTab1), delete(s.ImgTab1); end
            if isfile(s.ImgTab2), delete(s.ImgTab2); end
            if isfile(s.ImgTab3), delete(s.ImgTab3); end
        end
    end

    fprintf('PDF report saved successfully to:\n  %s\n', pdfFileName);
    open(pdfFileName);
end


%% ========================================================================
%  SHARED HELPER 1: Generic Validated Text Choice & Positive Integer Prompts
%  ========================================================================
function selected = promptChoice(promptMsg, validGroups, canonicalOutputs, errMsg)
    selected = "";
    while selected == ""
        ansStr = lower(strtrim(input(promptMsg, 's')));
        for i = 1:length(validGroups)
            if any(ansStr == validGroups{i})
                selected = canonicalOutputs(i);
                return;
            end
        end
        fprintf(errMsg);
    end
end

function val = promptPositiveInt(promptMsg)
    val = 0;
    while val < 1 || floor(val) ~= val
        val = input(promptMsg);
        if val < 1 || floor(val) ~= val
            fprintf('[Error] Please enter a positive integer (>= 1).\n');
        end
    end
end


%% ========================================================================
%  SHARED HELPER 2: Unified STL Loader & Unit Calibration
%  ========================================================================
function [outObj, fileName, V, F, trueDims_mm, unitLabel, canceled] = loadAndScaleSTL(useDiscreteGeom, autoScaleMm)
    outObj = []; fileName = ''; V = []; F = []; trueDims_mm = [0 0 0]; unitLabel = 'mm'; canceled = false;
    disp('Select an STL file to upload...');
    [fileName, filePath] = uigetfile('*.stl', 'Select STL Geometry File');
    if isequal(fileName, 0)
        canceled = true;
        return;
    end
    stlFile = fullfile(filePath, fileName);
    stlTri = stlread(stlFile);
    F = stlTri.ConnectivityList;
    V_raw = stlTri.Points;
    rawDims = range(V_raw);

    if autoScaleMm
        rawSize = max(rawDims);
        unitScale = 1e-3 * (rawSize > 5) + 1.0 * (rawSize <= 5);
        unitLabel = 'm';
        if rawSize > 5, unitLabel = 'mm'; end
    else
        fprintf('\nUploaded "%s" | Raw CAD Dimensions: %.2f x %.2f x %.2f units\n', ...
            fileName, rawDims(1), rawDims(2), rawDims(3));
        unitLabel = promptChoice('What units was this CAD file exported in? (mm, cm, in, m) [default: mm]: ', ...
            {["", "mm"], ["cm"], ["in", "inch", "inches"], ["m", "meters"]}, ["mm", "cm", "in", "m"], ...
            'Invalid unit. Please enter "mm", "cm", "in", or "m".\n');
        scaleMap = struct('mm', 1e-3, 'cm', 1e-2, 'in', 0.0254, 'm', 1.0);
        unitScale = scaleMap.(unitLabel);
    end

    V = V_raw * unitScale;
    trueDims_mm = range(V) * 1000;

    if useDiscreteGeom
        outObj = importGeometry(stlFile, FeatureAngle=75);
        if unitScale ~= 1.0, scale(outObj, unitScale); end
    else
        outObj = femodel(AnalysisType="structuralStatic", Geometry=stlFile);
        if unitScale ~= 1.0, outObj.Geometry = scale(outObj.Geometry, unitScale); end
    end
end


%% ========================================================================
%  SHARED HELPER 3: Unified Material Lookup & Custom Property Prompt
%  ========================================================================
function [matName, matProps] = promptMaterialChoice(materials, validMaterialNames, promptMsg, askCTE)
    matProps = [];
    matName = '';
    while isempty(matProps)
        fprintf('\nAvailable Materials: %s, Custom\n', strjoin(validMaterialNames, ', '));
        matInput = strtrim(input(promptMsg, 's'));

        if strcmpi(matInput, 'custom')
            matName = 'Custom';
            matProps = struct();
            matProps.E   = input('  Enter Young''s Modulus E (Pa, e.g., 200e9): ');
            matProps.nu  = input('  Enter Poisson''s Ratio nu (e.g., 0.30): ');
            if askCTE
                matProps.CTE = input('  Enter Thermal Expansion Coefficient CTE (1/°C, e.g., 12e-6): ');
                matProps.rho = 7850;
                matProps.yieldStr = 250e6;
            else
                matProps.CTE = 12e-6;
                matProps.rho = input('  Enter Material Density (kg/m^3, e.g., 7850): ');
                matProps.yieldStr = input('  Enter Yield Strength (Pa, e.g., 250e6): ');
            end
        else
            matchIdx = find(strcmpi(validMaterialNames, matInput), 1);
            if ~isempty(matchIdx)
                matName = validMaterialNames{matchIdx};
                matProps = materials.(matName);
            else
                fprintf('[Error] Invalid material "%s". Please select from the list.\n', matInput);
            end
        end
    end
end


%% ========================================================================
%  SHARED HELPER 4: Mesh Generation with Automatic Thin-Feature Fallback
%  ========================================================================
function model = generateMeshWithFallback(model, bboxSize_m)
    fprintf('[Status] Generating Mesh...\n');
    attempts = {
        {bboxSize_m / 12, bboxSize_m / 500,  "quadratic"}, ...
        {bboxSize_m / 8,  bboxSize_m / 2000, "linear"}, ...
        {bboxSize_m / 4,  1e-6,              "linear"}
    };
    for i = 1:length(attempts)
        try
            model = generateMesh(model, Hmax=attempts{i}{1}, Hmin=attempts{i}{2}, GeometricOrder=attempts{i}{3});
            return;
        catch
            if i < length(attempts)
                fprintf('[Warning] Mesh attempt %d failed. Relaxing mesh parameters...\n', i);
            end
        end
    end
    model = generateMesh(model);
end


%% ========================================================================
%  SHARED HELPER 5: Displacement Metrics & Movement Classifier
%  ========================================================================
function [uTotal_mm, maxDefl_m, maxDefl_mm, peakVec_mm, peakAxis_mm, defDir] = extractDisplacementMetrics(R)
    ux = R.Displacement.ux; uy = R.Displacement.uy; uz = R.Displacement.uz;
    uTotal_m = sqrt(ux.^2 + uy.^2 + uz.^2);
    uTotal_mm = uTotal_m * 1000;
    [maxDefl_m, maxIdx] = max(uTotal_m);
    maxDefl_mm = maxDefl_m * 1000;
    peakVec_mm = [ux(maxIdx), uy(maxIdx), uz(maxIdx)] * 1000;
    peakAxis_mm = [max(abs(ux)), max(abs(uy)), max(abs(uz))] * 1000;
    defDir = [0, 0, 0];
    if maxDefl_mm > 0, defDir = peakVec_mm / maxDefl_mm; end
end

function desc = describeMovement(peakDispVec, maxMag, forceVec)
    if maxMag < 1e-12
        desc = "Negligible movement";
        return;
    end

    axesNames = ["X", "Y", "Z"];
    [sortedDisp, idx] = sort(abs(peakDispVec), "descend");
    primarySign = "+"; if peakDispVec(idx(1)) < 0, primarySign = "-"; end

    if sortedDisp(2) > 0.40 * sortedDisp(1)
        secSign = "+"; if peakDispVec(idx(2)) < 0, secSign = "-"; end
        dirSummary = sprintf("Primarily %s%s & %s%s", primarySign, axesNames(idx(1)), secSign, axesNames(idx(2)));
    else
        dirSummary = sprintf("Primarily %s%s direction", primarySign, axesNames(idx(1)));
    end

    if isempty(forceVec)
        desc = sprintf("Thermal expansion/bending (%s)", dirSummary);
    else
        fMag = norm(forceVec); dMag = norm(peakDispVec);
        if fMag > 0 && dMag > 0
            cosAngle = abs(dot(peakDispVec, forceVec) / (dMag * fMag));
            if cosAngle > 0.85, motionType = "Direct Deflection along Load Axis";
            elseif cosAngle < 0.35, motionType = "Transverse Bending / Lateral Shift";
            else, motionType = "Combined Bending & Axial Deflection";
            end
        else
            motionType = "Zero External Load";
        end
        desc = sprintf("%s (%s)", motionType, dirSummary);
    end
end


%% ========================================================================
%  SHARED HELPER 6: Interactive 3D Viewport, Click & Key Callbacks
%  ========================================================================
function axSelect = setupInteractiveAxes(parentTab, F, V, cData, cmap)
    axSelect = axes("Parent", parentTab);
    patch("Parent", axSelect, "Faces", F, "Vertices", V * 1000, ...
        "FaceVertexCData", cData, "FaceColor", "flat", ...
        "EdgeColor", [0.25 0.25 0.25], "EdgeAlpha", 0.2, "FaceLighting", "gouraud");
    hold(axSelect, "on"); axis(axSelect, "equal"); grid(axSelect, "on");
    view(axSelect, 30, 30); camlight(axSelect, "headlight"); material(axSelect, "dull");
    xlabel(axSelect, "X (mm)"); ylabel(axSelect, "Y (mm)"); zlabel(axSelect, "Z (mm)");
    colormap(axSelect, cmap);
end

function waitForStep(fig)
    while ~fig.UserData.DoneCurrentStep && isvalid(fig)
        pause(0.1);
    end
    if ~isvalid(fig), error("Figure closed before selection completed."); end
end

function onMeshClick(fig, event)
    hPatch = fig.UserData.PatchHandle;
    axSelect = fig.UserData.SelectAxes;
    F = hPatch.Faces; V = hPatch.Vertices;
    triCenters = (V(F(:,1),:) + V(F(:,2),:) + V(F(:,3),:)) / 3;
    [~, closestTriIdx] = min(vecnorm(triCenters - event.IntersectionPoint, 2, 2));
    data = fig.UserData;

    if data.Mode == "thermal"
        if data.Step == "material"
            clickedCellID = data.TriCellIDs(closestTriIdx);
            data.BodyMaterialMap(clickedCellID) = data.ActiveMatIdx;
            fig.UserData = data;
            updateThermalColors(fig);
            fprintf('  -> Assigned Body/Cell #%d to Material #%d\n', clickedCellID, data.ActiveMatIdx);
        elseif data.Step == "bond"
            clickedCellID = data.TriCellIDs(closestTriIdx);
            if isempty(data.PendingBondBody)
                data.PendingBondBody = clickedCellID;
                fig.UserData = data;
                updateThermalColors(fig);
                colors = hPatch.FaceVertexCData;
                colors(data.TriCellIDs == clickedCellID, :) = repmat([0.95 0.75 0.10], sum(data.TriCellIDs == clickedCellID), 1);
                hPatch.FaceVertexCData = colors;
                title(axSelect, {sprintf('Body #%d selected — Now click second body to UNIFY', clickedCellID), 'Press ENTER when done'});
            else
                firstBody = data.PendingBondBody; data.PendingBondBody = [];
                if firstBody ~= clickedCellID
                    pair = sort([firstBody, clickedCellID]);
                    idx = find(data.BondedPairs(:,1) == pair(1) & data.BondedPairs(:,2) == pair(2), 1);
                    if ~isempty(idx), data.BondedPairs(idx, :) = [];
                    else, data.BondedPairs(end+1, :) = pair;
                    end
                end
                fig.UserData = data;
                updateThermalColors(fig);
                if ~isempty(data.BondedPairs)
                    colors = hPatch.FaceVertexCData;
                    for b = unique(data.BondedPairs(:))'
                        bMask = (data.TriCellIDs == b);
                        colors(bMask, :) = 0.5 * colors(bMask, :) + 0.5 * repmat([0.15 0.80 0.35], sum(bMask), 1);
                    end
                    hPatch.FaceVertexCData = colors;
                end
            end
        elseif data.Step == "fixed"
            clickedFaceID = data.TriFaceIDs(closestTriIdx);
            data.FixedFaces = toggleID(data.FixedFaces, clickedFaceID);
            fig.UserData = data;
            updateThermalColors(fig);
            colors = hPatch.FaceVertexCData;
            isFixed = ismember(data.TriFaceIDs, data.FixedFaces);
            colors(isFixed, :) = repmat([0.10 0.40 0.95], sum(isFixed), 1);
            hPatch.FaceVertexCData = colors;
            title(axSelect, {sprintf('Fixed Anchor Faces (Blue): [%s]', num2str(data.FixedFaces)), 'Press ENTER to solve'});
        end
    else
        clickedFaceID = data.TriFaceIDs(closestTriIdx);
        numTris = size(F, 1);
        if data.Step == "fixed"
            data.FixedFaces = toggleID(data.FixedFaces, clickedFaceID);
            colors = repmat([0.85 0.85 0.85], numTris, 1);
            colors(ismember(data.TriFaceIDs, data.FixedFaces), :) = repmat([0.15 0.45 0.95], sum(ismember(data.TriFaceIDs, data.FixedFaces)), 1);
            hPatch.FaceVertexCData = colors;
            title(axSelect, {sprintf("Fixed Faces (Blue): [%s]", num2str(data.FixedFaces)), "Press ENTER to continue"});
            fig.UserData = data;
        elseif data.Step == "load"
            if ismember(clickedFaceID, data.FixedFaces)
                title(axSelect, {sprintf("Face %d is FIXED (Blue) and cannot be loaded!", clickedFaceID), "Click a DIFFERENT wall"});
                return;
            end
            data.LoadFaces = toggleID(data.LoadFaces, clickedFaceID);
            colors = repmat([0.85 0.85 0.85], numTris, 1);
            colors(ismember(data.TriFaceIDs, data.FixedFaces), :) = repmat([0.15 0.45 0.95], sum(ismember(data.TriFaceIDs, data.FixedFaces)), 1);
            colors(ismember(data.TriFaceIDs, data.LoadFaces), :)  = repmat([0.90 0.20 0.20], sum(ismember(data.TriFaceIDs, data.LoadFaces)), 1);
            hPatch.FaceVertexCData = colors;
            title(axSelect, {sprintf("Fixed: [%s] (Blue) | Force Faces: [%s] (Red)", num2str(data.FixedFaces), num2str(data.LoadFaces)), "Press ENTER to solve"});
            fig.UserData = data;
        end
    end
end

function list = toggleID(list, id)
    if ismember(id, list), list(list == id) = [];
    else, list(end+1) = id;
    end
end

function updateThermalColors(fig)
    data = fig.UserData;
    hPatch = data.PatchHandle;
    colors = zeros(size(hPatch.Faces, 1), 3);
    for c = 1:length(data.BodyMaterialMap)
        cMask = (data.TriCellIDs == c);
        colors(cMask, :) = repmat(data.MatPalette(data.BodyMaterialMap(c), :), sum(cMask), 1);
    end
    hPatch.FaceVertexCData = colors;
end

function onKeyFinishStep(fig, event)
    if strcmpi(event.Key, "return")
        data = fig.UserData;
        if data.Mode == "structural"
            if data.Step == "fixed" && isempty(data.FixedFaces)
                title(data.SelectAxes, {"You must click at least ONE fixed wall (Blue) before pressing ENTER!"}); return;
            elseif data.Step == "load" && isempty(data.LoadFaces)
                title(data.SelectAxes, {"You must click at least ONE force wall (Red) before pressing ENTER!"}); return;
            end
        end
        data.DoneCurrentStep = true;
        fig.UserData = data;
    end
end


%% ========================================================================
%  SHARED HELPER 7: Multi-Body Bonding & Thermal Collision Detection
%  ========================================================================
function coupledCount = unifyConnectedBodyPairs(model, bondedPairs, V, F, triFaceIDs)
    coupledCount = 0;
    matingTol = 5e-3 * max(range(V));
    maxFaceID = max(triFaceIDs);
    faceMin = inf(maxFaceID, 3); faceMax = -inf(maxFaceID, 3);
    facePts = cell(maxFaceID, 1); faceValid = false(maxFaceID, 1);

    for fID = 1:maxFaceID
        mask = (triFaceIDs == fID);
        if any(mask)
            tris = F(mask, :);
            pts = V(unique(tris(:)), :);
            facePts{fID} = pts; faceMin(fID, :) = min(pts, [], 1);
            faceMax(fID, :) = max(pts, [], 1); faceValid(fID) = true;
        end
    end

    for p = 1:size(bondedPairs, 1)
        fList1 = cellFaces(model.Geometry, bondedPairs(p, 1));
        fList2 = cellFaces(model.Geometry, bondedPairs(p, 2));
        pairCoupled = 0; bestDist = inf; bestF1 = []; bestF2 = [];

        for i = 1:length(fList1)
            f1 = fList1(i);
            if f1 > maxFaceID || ~faceValid(f1), continue; end
            for j = 1:length(fList2)
                f2 = fList2(j);
                if f2 > maxFaceID || ~faceValid(f2) || f1 == f2, continue; end
                [~, d] = knnsearch(facePts{f1}, facePts{f2});
                minD = min(d);
                if minD < bestDist, bestDist = minD; bestF1 = f1; bestF2 = f2; end

                overlap = all(faceMax(f1, :) + matingTol >= faceMin(f2, :)) && all(faceMax(f2, :) + matingTol >= faceMin(f1, :));
                if overlap && minD <= matingTol
                    try
                        model.FaceInteraction(f1, f2) = faceInteraction(Behavior="tied");
                        coupledCount = coupledCount + 1; pairCoupled = pairCoupled + 1;
                    catch
                    end
                end
            end
        end

        if pairCoupled == 0 && ~isempty(bestF1)
            try
                model.FaceInteraction(bestF1, bestF2) = faceInteraction(Behavior="tied");
                coupledCount = coupledCount + 1;
            catch
            end
        end
    end
end

function [collisionDetected, reportStr, minClearance_mm] = checkThermalCollision(R, model, bondedPairs)
    collisionDetected = false; minClearance_mm = inf;
    origNodes = R.Mesh.Nodes';
    defNodes = origNodes + [R.Displacement.ux, R.Displacement.uy, R.Displacement.uz];
    tets = R.Mesh.Elements(1:4, :)';

    vol6   = dot(defNodes(tets(:,2),:)-defNodes(tets(:,1),:), cross(defNodes(tets(:,3),:)-defNodes(tets(:,1),:), defNodes(tets(:,4),:)-defNodes(tets(:,1),:), 2), 2);
    vol6_0 = dot(origNodes(tets(:,2),:)-origNodes(tets(:,1),:), cross(origNodes(tets(:,3),:)-origNodes(tets(:,1),:), origNodes(tets(:,4),:)-origNodes(tets(:,1),:), 2), 2);
    invertedCount = sum(sign(vol6) ~= sign(vol6_0) | abs(vol6) < 1e-18);

    if invertedCount > 0
        collisionDetected = true; minClearance_mm = 0;
        reportStr = sprintf('COLLISION DETECTED (Self-intersection / %d inverted elements)', invertedCount);
        return;
    end

    numCells = model.Geometry.NumCells;
    if numCells > 1
        cellIDs = zeros(size(tets, 1), 1);
        for c = 1:numCells
            try, cellIDs(findElements(R.Mesh, "region", Cell=c)) = c; catch, end
        end
        adj = eye(numCells);
        for p = 1:size(bondedPairs, 1)
            a = bondedPairs(p, 1); b = bondedPairs(p, 2);
            if a <= numCells && b <= numCells, adj(a, b) = 1; adj(b, a) = 1; end
        end
        unifiedGroupOfCell = conncomp(graph(adj));
        elemGroupIDs = zeros(size(tets, 1), 1);
        elemGroupIDs(cellIDs > 0) = unifiedGroupOfCell(cellIDs(cellIDs > 0));
        uniqueGroups = unique(elemGroupIDs(elemGroupIDs > 0));

        for i = 1:(length(uniqueGroups) - 1)
            for j = (i + 1):length(uniqueGroups)
                tetsA = tets(elemGroupIDs == uniqueGroups(i), :);
                tetsB = tets(elemGroupIDs == uniqueGroups(j), :);
                if isempty(tetsA) || isempty(tetsB), continue; end

                triA = freeBoundary(triangulation(tetsA, defNodes));
                triB = freeBoundary(triangulation(tetsB, defNodes));
                ptsA = defNodes(unique(triA(:)), :);
                ptsB = defNodes(unique(triB(:)), :);

                if any(isPointInsideClosedMesh(ptsB, triangulation(triA, defNodes))) || ...
                   any(isPointInsideClosedMesh(ptsA, triangulation(triB, defNodes)))
                    collisionDetected = true; minClearance_mm = 0;
                    reportStr = sprintf('COLLISION DETECTED (Body groups #%d & #%d interpenetrate)', uniqueGroups(i), uniqueGroups(j));
                    return;
                end
                [~, dists] = knnsearch(ptsA, ptsB);
                minClearance_mm = min(minClearance_mm, min(dists) * 1000);
            end
        end
    end

    if isinf(minClearance_mm)
        reportStr = 'NO COLLISION DETECTED (Single unified body — no self-intersection)';
    else
        reportStr = sprintf('NO COLLISION DETECTED (Min clearance between separate bodies: %.4f mm)', minClearance_mm);
    end
end

function inside = isPointInsideClosedMesh(queryPts, TR)
    F = TR.ConnectivityList; V = TR.Points;
    inside = false(size(queryPts, 1), 1);
    candIdx = find(all(queryPts > min(V, [], 1) + 1e-7, 2) & all(queryPts < max(V, [], 1) - 1e-7, 2));
    if isempty(candIdx), return; end

    v0 = V(F(:,1), :); v1 = V(F(:,2), :); v2 = V(F(:,3), :);
    triMinX = min([v0(:,1), v1(:,1), v2(:,1)], [], 2); triMaxX = max([v0(:,1), v1(:,1), v2(:,1)], [], 2);
    triMinY = min([v0(:,2), v1(:,2), v2(:,2)], [], 2); triMaxY = max([v0(:,2), v1(:,2), v2(:,2)], [], 2);

    for k = 1:length(candIdx)
        p = queryPts(candIdx(k), :);
        xyCand = find(p(1) >= triMinX & p(1) <= triMaxX & p(2) >= triMinY & p(2) <= triMaxY);
        hits = 0;
        for t = 1:length(xyCand)
            idx = xyCand(t);
            a = v0(idx, :); b = v1(idx, :); c = v2(idx, :);
            denom = (b(2) - c(2))*(a(1) - c(1)) + (c(1) - b(1))*(a(2) - c(2));
            if abs(denom) < 1e-16, continue; end
            w1 = ((b(2) - c(2))*(p(1) - c(1)) + (c(1) - b(1))*(p(2) - c(2))) / denom;
            w2 = ((c(2) - a(2))*(p(1) - c(1)) + (a(1) - c(1))*(p(2) - c(2))) / denom;
            w3 = 1 - w1 - w2;
            if w1 > 1e-5 && w2 > 1e-5 && w3 > 1e-5 && (w1*a(3) + w2*b(3) + w3*c(3) > p(3) + 1e-7)
                hits = hits + 1;
            end
        end
        inside(candIdx(k)) = mod(hits, 2) == 1;
    end
end


%% ========================================================================
%  SHARED HELPER 8: Snapshot Capture & PDF Report Helpers
%  ========================================================================
function varargout = captureTabSnapshots(tabGroup, tabs, prefix)
    varargout = cell(1, length(tabs));
    for i = 1:length(tabs)
        imgPath = fullfile(tempdir, sprintf('%s_tab%d.png', prefix, i));
        tabGroup.SelectedTab = tabs{i};
        drawnow;
        exportgraphics(tabs{i}, imgPath, Resolution=200);
        varargout{i} = imgPath;
    end
end

function appendSummaryPage(pdfFile, titleStr, subStr, leftCol, rightCol, imgPath, figTitle)
    fig = figure('Visible', 'off', 'Color', 'w', 'Position', [100, 100, 850, 1100]);
    axH = axes(fig, 'Position', [0.07, 0.89, 0.86, 0.08], 'Visible', 'off');
    xlim(axH, [0 1]); ylim(axH, [0 1]);
    text(axH, 0, 0.72, titleStr, 'FontName', 'Helvetica', 'FontSize', 14.5, 'FontWeight', 'bold', 'Color', 'k');
    text(axH, 0, 0.30, subStr, 'FontName', 'Helvetica', 'FontSize', 10, 'Color', 'k', 'Interpreter', 'none');
    line(axH, [0 1], [0.08 0.08], 'Color', 'k', 'LineWidth', 1.5);

    axB = axes(fig, 'Position', [0.07, 0.45, 0.86, 0.42], 'XTick', [], 'YTick', [], ...
        'Box', 'on', 'XColor', 'k', 'YColor', 'k', 'LineWidth', 1.0, 'Color', [0.98 0.98 0.98]);
    xlim(axB, [0 1]); ylim(axB, [0 1]);
    text(axB, 0.025, 0.95, leftCol, 'FontName', 'Helvetica', 'FontSize', 8.8, 'Color', 'k', 'VerticalAlignment', 'top', 'Interpreter', 'none');
    line(axB, [0.505 0.505], [0.05 0.95], 'Color', [0.75 0.75 0.75], 'LineWidth', 0.8);
    text(axB, 0.53, 0.95, rightCol, 'FontName', 'Helvetica', 'FontSize', 8.8, 'Color', 'k', 'VerticalAlignment', 'top', 'Interpreter', 'none');

    axI = axes(fig, 'Position', [0.10, 0.05, 0.80, 0.36]);
    imshow(imread(imgPath), 'Parent', axI); axis(axI, 'image');
    title(axI, figTitle, 'FontName', 'Helvetica', 'FontSize', 10.5, 'FontWeight', 'bold', 'Color', 'k');

    exportgraphics(fig, pdfFile, Append=true, ContentType='image', Resolution=250);
    close(fig);
end

function appendFullImagePage(pdfFile, titleStr, subStr, imgPath)
    fig = figure('Visible', 'off', 'Color', 'w', 'Position', [100, 100, 1100, 850]);
    axH = axes(fig, 'Position', [0.06, 0.88, 0.88, 0.08], 'Visible', 'off');
    xlim(axH, [0 1]); ylim(axH, [0 1]);
    text(axH, 0.5, 0.68, titleStr, 'FontName', 'Helvetica', 'FontSize', 14, 'FontWeight', 'bold', 'Color', 'k', 'HorizontalAlignment', 'center');
    text(axH, 0.5, 0.25, subStr, 'FontName', 'Helvetica', 'FontSize', 10, 'Color', 'k', 'HorizontalAlignment', 'center', 'Interpreter', 'none');
    line(axH, [0 1], [0.05 0.05], 'Color', 'k', 'LineWidth', 1.2);

    axI = axes(fig, 'Position', [0.06, 0.07, 0.88, 0.78]);
    imshow(imread(imgPath), 'Parent', axI); axis(axI, 'image');

    exportgraphics(fig, pdfFile, Append=true, ContentType='image', Resolution=250);
    close(fig);
end

%% Code Help Resources

% [1] Google, "AI assistance with MATLAB code generation, debugging, troubleshooting, programming explanations, and engineering material research," gemini.google.com, 2025. https://gemini.google.com/app
% [2] Anthropic, Claude, "AI assistance with general project guidance, MATLAB programming, troubleshooting, and explanations," Nov. 30, 2026. [Online]. Available: https://claude.ai/
% [3] MathWorks, "Thermal Stress Analysis of Jet Engine Turbine Blade," MATLAB & Simulink Help Center. https://www.mathworks.com/help/pde/ug/thermal-stress-analysis-of-jet-engine-turbine-blade.html 
% [4] The MathWorks, Inc., "Thermal Deflection of Bimetallic Beam," MathWorks. https://www.mathworks.com/help/pde/ug/thermal-deflection-of-bimetallic-beam.html  
% [5] MATLAB, Structural Analysis Using Finite Element Method (FEM) in MATLAB | Part 1, (Nov. 04, 2020). Accessed: Dec. 04, 2026. [Video]. Available: https://www.youtube.com/watch?v=-i366j61vok 
% [6] Canvas, "8A.2 while loops". Available: https://utk.instructure.com/courses/261747/pages/8a-dot-2-while-loops?module_item_id=6695368 
% [7] Canvas, "8B.1 For Loops in MATLAB". Available: https://utk.instructure.com/courses/261747/pages/8b-dot-1-for-loops-in-matlab?module_item_id=6695381 
% [8] Canvas, "7B.1 Logical Operators". Available: https://utk.instructure.com/courses/261747/pages/7b-dot-1-logical-operators?module_item_id=6695294 
% [9] Canvas, "6A.2 Local Functions". Available: https://utk.instructure.com/courses/261747/pages/6a-dot-2-local-functions-2?module_item_id=6695265  




