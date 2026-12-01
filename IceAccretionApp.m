function varargout = IceAccretionApp()
%ICEACCRETIONAPP  Interactive ice accretion model for an aircraft wing section.
%
%   IceAccretionApp          opens the app
%   fig = IceAccretionApp    also returns the figure handle
%
%   Choose a case, edit flight/cloud conditions, geometry and model options,
%   then Run. Each ice layer is drawn as it grows. Result tabs show the ice
%   shape, droplet trajectories, collection efficiency, heat transfer
%   coefficient, freezing fraction and surface temperature, ice growth,
%   a summary and a built-in parametric sweep. A layer slider selects which
%   time layer the distributions refer to.
%
%   Requires MATLAB R2020b or newer. Engine: simulateIcing.m
%
%   MECH 453 - Heat Transfer, Ice Accretion on Aircraft Wings

%% ------------------------------------------------------------ data -----
presets  = icePresets();
deg = char(176);
sweepPars = {'Air temperature Tinf (degC)', 'Airspeed V (m/s)', ...
    'Liquid water content LWC (g/m^3)', 'Droplet size MVD (um)', ...
    'Exposure time (min)', 'Angle of attack (deg)', 'Chord c (m)', ...
    'Number of layers'};
sweepMet = {'Ice mass per span (g/m)', 'Maximum ice thickness (mm)', ...
    'Freezing fraction at stagnation (-)', 'Overall collection efficiency E (-)', ...
    'Fraction of impinging water frozen (-)', 'Ice cross-section area (mm^2)'};
res = [];  running = false;  stopReq = false;  sweep = [];

%% ---------------------------------------------------------- figure -----
fig = uifigure('Name', 'MECH 453  |  Ice Accretion on Aircraft Wings', ...
    'Position', [40 40 1480 880], 'CloseRequestFcn', @onClose);
mainG = uigridlayout(fig, [1 2]);
mainG.ColumnWidth = {470, '1x'};  mainG.Padding = [8 8 8 8];

leftG = uigridlayout(mainG, [4 1]);
leftG.RowHeight = {30, '1x', 72, 130};  leftG.Padding = [0 0 0 0];
presetG = uigridlayout(leftG, [1 3]);
presetG.ColumnWidth = {44, '1x', 62};  presetG.Padding = [0 0 0 0];
uilabel(presetG, 'Text', 'Case:', 'FontWeight', 'bold');
ddPreset = uidropdown(presetG, 'Items', presets, 'Value', presets{1}, ...
    'ValueChangedFcn', @(src,~) loadPreset(src.Value));
uibutton(presetG, 'push', 'Text', 'Reset', 'ButtonPushedFcn', @(~,~) loadPreset(ddPreset.Value));

tgIn = uitabgroup(leftG);
% ---------------------------------------------------- flight & cloud
tFl = uitab(tgIn, 'Title', 'Flight & cloud');
gFl = formGrid(tFl, 10);
efV    = numRow(gFl, 1, 'Airspeed V', 'm/s', [1 400]);
efT    = numRow(gFl, 2, 'Air temperature T_inf', [deg 'C'], [-60 -0.01]);
efLWC  = numRow(gFl, 3, 'Liquid water content LWC', 'g/m³', [0 5]);
efMVD  = numRow(gFl, 4, 'Droplet size MVD', 'µm', [1 500]);
efP    = numRow(gFl, 5, 'Static pressure', 'kPa', [10 120]);
efTime = numRow(gFl, 6, 'Exposure time', 'min', [0.01 600]);
efA    = numRow(gFl, 7, 'Angle of attack', deg, [-15 15]);
lblFl  = infoRow(gFl, 8, 3);

% ---------------------------------------------------- geometry
tGe = uitab(tgIn, 'Title', 'Geometry');
gGe = formGrid(tGe, 7);
ddShape = ddRow(gGe, 1, 'Body', {'NACA 4-digit aerofoil', 'Circular cylinder'}, ...
    @(~,~) refreshAll());
lbNaca = uilabel(gGe, 'Text', 'NACA code', 'HorizontalAlignment', 'right');
lbNaca.Layout.Row = 2;  lbNaca.Layout.Column = 1;
efNaca = uieditfield(gGe, 'text', 'Value', '0012', 'ValueChangedFcn', @(~,~) refreshAll());
efNaca.Layout.Row = 2;  efNaca.Layout.Column = 2;
efC    = numRow(gGe, 3, 'Chord c (or diameter)', 'm', [0.005 20]);
efPan  = numRow(gGe, 4, 'Surface panels', '-', [60 600]);
efPan.RoundFractionalValues = 'on';
lblGe  = infoRow(gGe, 5, 3);

% ---------------------------------------------------- model
tMo = uitab(tgIn, 'Title', 'Model');
gMo = formGrid(tMo, 12);
efLay  = numRow(gMo, 1, 'Time layers (geometry updates)', '-', [1 40]);
efLay.RoundFractionalValues = 'on';
efDrop = numRow(gMo, 2, 'Droplets in impingement band', '-', [10 400]);
efDrop.RoundFractionalValues = 'on';
efRe   = numRow(gMo, 3, 'Transition Re_s = Ue s / nu', '-', [1e3 1e8]);
ddDens = ddRow(gMo, 4, 'Ice density', {'Macklin (rime) / 917 glaze', 'Constant'}, ...
    @(~,~) refreshAll());
efRho  = numRow(gMo, 5, 'Constant ice density', 'kg/m³', [50 917]);
efSm   = numRow(gMo, 6, 'Smoothing passes per layer', '-', [0 20]);
efSm.RoundFractionalValues = 'on';
lblMo = infoRow(gMo, 7, 5);
lblMo.Text = {['Per layer: panel-method flow on the current shape -> droplet ' ...
    'trajectories -> beta(s) -> h(s) (Smith-Spalding laminar / flat-plate ' ...
    'turbulent) -> Messinger balance with runback -> ice thickness ' ...
    'dh = m_ice dt / rho_ice grown along the surface normal.'], '', ...
    ['More layers = ice shape feeds back on the flow and the catch ' ...
    '(slower). One layer = classical single-step prediction.']};

% ---------------------------------------------------- buttons, status
btnG = uigridlayout(leftG, [2 2]);  btnG.Padding = [0 0 0 0];
btnRun = uibutton(btnG, 'push', 'Text', 'Run ice accretion', 'FontWeight', 'bold', ...
    'BackgroundColor', [0.15 0.45 0.75], 'FontColor', [1 1 1], 'ButtonPushedFcn', @(~,~) runSim());
btnStop = uibutton(btnG, 'push', 'Text', 'Stop after this layer', 'Enable', 'off', ...
    'BackgroundColor', [0.75 0.2 0.2], 'FontColor', [1 1 1], 'ButtonPushedFcn', @(~,~) requestStop());
btnExp = uibutton(btnG, 'push', 'Text', 'Export results (.mat / shape .csv)', ...
    'ButtonPushedFcn', @(~,~) exportResults());
btnPng = uibutton(btnG, 'push', 'Text', 'Save current plot (PNG)', ...
    'ButtonPushedFcn', @(~,~) savePlot());
txtStatus = uitextarea(leftG, 'Editable', 'off', 'FontName', 'Courier New', 'FontSize', 11, ...
    'Value', {'Ready. Choose a case and press Run.'});

%% ------------------------------------------------------ right column ----
rightG = uigridlayout(mainG, [3 1]);
rightG.RowHeight = {'1x', 32, 30};  rightG.Padding = [0 0 0 0];
tgOut = uitabgroup(rightG);
[tabShape, pnlShape, axShape] = axesTab('Ice shape', [1 1]);
[tabTraj,  pnlTraj,  axTraj]  = axesTab('Droplet trajectories', [1 1]);
[tabBeta,  pnlBeta,  axBeta]  = axesTab('Collection efficiency', [1 1]);
[tabHT,    pnlHT,    axHT]    = axesTab('Heat transfer', [2 1]);
[tabFr,    pnlFr,    axFr]    = axesTab('Freezing & temperature', [2 1]);
[tabGr,    pnlGr,    axGr]    = axesTab('Ice growth', [1 2]);
tabSum = uitab(tgOut, 'Title', 'Summary');
gSum = uigridlayout(tabSum, [1 1]);
txtSum = uitextarea(gSum, 'Editable', 'off', 'FontName', 'Courier New', 'FontSize', 12, ...
    'Value', {'Run a case to see the summary.'});

tabSw = uitab(tgOut, 'Title', 'Parametric sweep');
gSw = uigridlayout(tabSw, [2 1]);  gSw.RowHeight = {64, '1x'};
gSwC = uigridlayout(gSw, [2 6]);  gSwC.Padding = [0 0 0 0];
gSwC.ColumnWidth = {78, '1x', 56, '1x', 110, 120};
uilabel(gSwC, 'Text', 'Parameter:', 'HorizontalAlignment', 'right');
ddSwPar = uidropdown(gSwC, 'Items', sweepPars, 'ValueChangedFcn', @(~,~) suggestValues());
uilabel(gSwC, 'Text', 'Values:', 'HorizontalAlignment', 'right');
efSwVal = uieditfield(gSwC, 'text', 'Value', '-30 -20 -15 -10 -6 -3', ...
    'Tooltip', 'Space/comma separated list or MATLAB syntax, e.g. linspace(-30,-3,6)');
btnSw = uibutton(gSwC, 'push', 'Text', 'Run sweep', 'FontWeight', 'bold', ...
    'ButtonPushedFcn', @(~,~) runSweep());
btnSwX = uibutton(gSwC, 'push', 'Text', 'Export sweep CSV', 'ButtonPushedFcn', @(~,~) exportSweep());
uilabel(gSwC, 'Text', 'Metric:', 'HorizontalAlignment', 'right');
ddSwMet = uidropdown(gSwC, 'Items', sweepMet, 'ValueChangedFcn', @(~,~) plotSweep());
lblSw = uilabel(gSwC, 'WordWrap', 'on', 'Text', ['All other inputs are taken from the ' ...
    'panels on the left. Tip: use 1-3 layers for quick sweeps.']);
lblSw.Layout.Column = [3 6];
pnlSw = uipanel(gSw, 'BorderType', 'none', 'BackgroundColor', [1 1 1]);
gSwA = uigridlayout(pnlSw, [1 2]);  gSwA.BackgroundColor = [1 1 1];
axSw = {uiaxes(gSwA), uiaxes(gSwA)};

% ---------------------------------------------------- layer slider row
lyG = uigridlayout(rightG, [1 4]);
lyG.ColumnWidth = {60, 80, '1x', 260};  lyG.Padding = [0 0 0 0];
uilabel(lyG, 'Text', 'Layer:', 'FontWeight', 'bold');
btnPlay = uibutton(lyG, 'push', 'Text', 'Play', 'ButtonPushedFcn', @(~,~) playLayers());
sld = uislider(lyG, 'Limits', [1 2], 'Value', 1, 'MajorTicks', [], 'MinorTicks', [], ...
    'ValueChangedFcn', @(src,~) showLayer(round(src.Value)), ...
    'ValueChangingFcn', @(~,ev) showLayer(round(ev.Value)));
lblLayer = uilabel(lyG, 'Text', 'No results yet', 'FontWeight', 'bold');

optG = uigridlayout(rightG, [1 5]);
optG.ColumnWidth = {170, 170, 170, 150, '1x'};  optG.Padding = [0 0 0 0];
cbZoom = uicheckbox(optG, 'Text', 'Zoom on leading edge', 'Value', true, ...
    'ValueChangedFcn', @(~,~) redraw());
cbAll = uicheckbox(optG, 'Text', 'Show every layer', 'Value', true, ...
    'ValueChangedFcn', @(~,~) redraw());
cbFill = uicheckbox(optG, 'Text', 'Shade the ice', 'Value', true, ...
    'ValueChangedFcn', @(~,~) redraw());
cbFull = uicheckbox(optG, 'Text', 'Trajectories: full view', 'Value', false, ...
    'ValueChangedFcn', @(~,~) redraw());

loadPreset(presets{1});
tgOut.SelectedTab = tabShape;
if nargout > 0, varargout{1} = fig; end

%% =======================================================================
%%                              UI helpers
%% =======================================================================
    function g = formGrid(parent, nRows)
        g = uigridlayout(parent, [nRows+1 3]);
        g.ColumnWidth = {200, '1x', 60};
        g.RowHeight = [repmat({24}, 1, nRows), {'1x'}];
        g.RowSpacing = 6;  g.Scrollable = 'on';
    end

    function ef = numRow(g, row, label, unit, lims)
        l1 = uilabel(g, 'Text', label, 'HorizontalAlignment', 'right');
        l1.Layout.Row = row;  l1.Layout.Column = 1;
        ef = uieditfield(g, 'numeric', 'Limits', lims, 'ValueDisplayFormat', '%.6g', ...
            'ValueChangedFcn', @(~,~) refreshAll());
        ef.Layout.Row = row;  ef.Layout.Column = 2;
        l2 = uilabel(g, 'Text', unit);
        l2.Layout.Row = row;  l2.Layout.Column = 3;
    end

    function dd = ddRow(g, row, label, items, cb)
        l1 = uilabel(g, 'Text', label, 'HorizontalAlignment', 'right');
        l1.Layout.Row = row;  l1.Layout.Column = 1;
        dd = uidropdown(g, 'Items', items, 'ValueChangedFcn', cb);
        dd.Layout.Row = row;  dd.Layout.Column = [2 3];
    end

    function l1 = infoRow(g, row, span)
        l1 = uilabel(g, 'Text', '', 'FontColor', [0.15 0.3 0.6], 'WordWrap', 'on', ...
            'VerticalAlignment', 'top');
        l1.Layout.Row = [row row+span-1];  l1.Layout.Column = [1 3];
    end

    function [tab, pnl, ax] = axesTab(title, grid)
        tab = uitab(tgOut, 'Title', title);
        g = uigridlayout(tab, [1 1]);  g.Padding = [4 4 4 4];
        pnl = uipanel(g, 'BorderType', 'none', 'BackgroundColor', [1 1 1]);
        ga = uigridlayout(pnl, grid);  ga.BackgroundColor = [1 1 1];
        if prod(grid) == 1
            ax = uiaxes(ga);
        else
            ax = cell(1, prod(grid));
            for q = 1:prod(grid), ax{q} = uiaxes(ga); end
        end
    end

%% =======================================================================
%%                        inputs <-> parameters
%% =======================================================================
    function loadPreset(name)
        p = icePresets(name);
        ddPreset.Value = name;
        efV.Value = p.V;  efT.Value = p.Tinf;  efLWC.Value = p.LWC;  efMVD.Value = p.MVD;
        efP.Value = p.pinf/1e3;  efTime.Value = p.time/60;  efA.Value = p.alpha;
        if strcmpi(p.shape, 'cylinder'), ddShape.Value = 'Circular cylinder';
        else, ddShape.Value = 'NACA 4-digit aerofoil'; end
        efNaca.Value = p.naca;  efC.Value = p.c;  efPan.Value = p.nPanels;
        efLay.Value = p.nLayers;  efDrop.Value = p.nDrop;  efRe.Value = p.ReTr;
        if strcmpi(p.density, 'macklin'), ddDens.Value = ddDens.Items{1};
        else, ddDens.Value = ddDens.Items{2}; end
        efRho.Value = p.rhoIce;  efSm.Value = p.smooth;
        refreshAll();
        setStatus({['Loaded: ' name], 'Press Run ice accretion.'});
    end

    function p = readParams()
        p.name = ddPreset.Value;
        if strcmp(ddShape.Value, 'Circular cylinder'), p.shape = 'cylinder';
        else, p.shape = 'naca'; end
        p.naca = strtrim(efNaca.Value);
        if strcmp(p.shape, 'naca') && (numel(p.naca) ~= 4 || any(~isstrprop(p.naca, 'digit')))
            error('The NACA code must have four digits, e.g. 0012 or 2412.');
        end
        p.c = efC.Value;  p.alpha = efA.Value;  p.nPanels = round(efPan.Value);
        p.V = efV.Value;  p.Tinf = efT.Value;  p.LWC = efLWC.Value;  p.MVD = efMVD.Value;
        p.pinf = efP.Value*1e3;  p.time = efTime.Value*60;
        p.nLayers = round(efLay.Value);  p.nDrop = round(efDrop.Value);
        p.ReTr = efRe.Value;  p.smooth = round(efSm.Value);
        if strcmp(ddDens.Value, ddDens.Items{1}), p.density = 'macklin';
        else, p.density = 'constant'; end
        p.rhoIce = efRho.Value;
    end

    function refreshAll()
        isNaca = strcmp(ddShape.Value, 'NACA 4-digit aerofoil');
        efNaca.Enable = onoff(isNaca);
        efRho.Enable = onoff(strcmp(ddDens.Value, 'Constant'));
        try
            p = readParams();
        catch
            return
        end
        air = airProps(p.Tinf, p.pinf);
        d = p.MVD*1e-6;
        if isNaca
            t = str2double(p.naca(3:4))/100;
            rLE = 1.1019*t^2*p.c;
            lblGe.Text = sprintf(['Leading-edge radius r_LE = 1.1019 t^2 c = %.2f mm ' ...
                '(t = %.0f%%).  Panels are clustered at the leading edge.'], rLE*1e3, 100*t);
        else
            rLE = p.c/2;
            lblGe.Text = sprintf('Cylinder radius %.1f mm (no circulation, no Kutta condition).', rLE*1e3);
        end
        K = 1000*d^2*p.V/(9*air.mu*2*rLE);
        Re = air.rho*p.V*d/air.mu;
        ls = 1/(0.8388 + 0.001483*Re + 0.1847*sqrt(Re));
        K0 = 0.125 + ls*(K - 0.125);
        lblFl.Text = {sprintf(['Air: rho = %.3f kg/m³, mu = %.3g Pa·s, k = %.4f W/m·K, ' ...
            'Pr = %.3f'], air.rho, air.mu, air.k, air.Pr), ...
            sprintf(['Droplet Stokes number (chord) = %.3g,  droplet Re = %.3g,  ' ...
            'inertia parameter on the LE radius K0 = %.3g'], ...
            1000*d^2*p.V/(18*air.mu*p.c), Re, K0), ...
            sprintf(['Free-stream water flux LWC·V = %.3g g/m²s;  kinetic heating ' ...
            'V²/2cp = %.2f K;  water reaching %.0f min: %.3g kg/m² of frontal area'], ...
            p.LWC*p.V, p.V^2/(2*1005), p.time/60, p.LWC*1e-3*p.V*p.time)};
    end

%% =======================================================================
%%                              run
%% =======================================================================
    function runSim()
        if running, return; end
        try
            p = readParams();
        catch ME
            uialert(fig, ME.message, 'Input error');  return
        end
        stopReq = false;  setRunning(true);
        tgOut.SelectedTab = tabShape;
        setStatus({'Running layer 1 ...'});  drawnow;
        try
            r = simulateIcing(p, @onLayer);
        catch ME
            if isvalid(fig), setRunning(false); uialert(fig, ME.message, 'Solver error'); end
            return
        end
        if ~isvalid(fig), return; end
        setRunning(false);
        res = r;
        assignin('base', 'iceResults', res);
        nL = numel(res.layer);
        sld.Limits = [1 max(nL, 2)];  sld.Value = nL;
        showLayer(nL);  writeSummary();
        setStatus({sprintf('Finished (%s) in %.1f s: %s.', res.status, res.wallTime, res.regimeName), ...
            sprintf('Ice mass %.1f g per m span, max thickness %.2f mm, E = %.3f.', ...
                res.iceMass*1e3, res.maxThick*1e3, res.E), ...
            'Saved to the workspace variable "iceResults".'});
    end

    function cont = onLayer(k, r)
        cont = ~stopReq && isvalid(fig);
        if ~cont, return; end
        res = r;
        drawShape(axShape, r, k);
        setStatus({sprintf('Layer %d of %d done  (t = %.2f min)', k, r.params.nLayers, ...
            r.times(k+1)/60), sprintf('Ice so far: %.1f g/m;  this layer: %s', ...
            r.massHist(k+1)*1e3, regimeText(r.layer(k).regime)), ...
            'Computing next layer ...'});
        drawnow;
        cont = ~stopReq && isvalid(fig);
    end

    function requestStop()
        stopReq = true;
    end

    function setRunning(tf)
        running = tf;
        btnRun.Enable = onoff(~tf);  btnStop.Enable = onoff(tf);
        btnExp.Enable = onoff(~tf);  btnSw.Enable = onoff(~tf);
        ddPreset.Enable = onoff(~tf);  sld.Enable = onoff(~tf);  btnPlay.Enable = onoff(~tf);
    end

%% =======================================================================
%%                              plots
%% =======================================================================
    function redraw()
        if ~isempty(res) && ~running, showLayer(round(sld.Value)); end
    end

    function showLayer(k)
        if isempty(res) || running, return; end
        nL = numel(res.layer);  k = min(max(k, 1), nL);
        lblLayer.Text = sprintf('Layer %d / %d   (t = %.2f to %.2f min)', k, nL, ...
            res.times(k)/60, res.times(k+1)/60);
        drawShape(axShape, res, k);
        drawTraj(k);  drawBeta(k);  drawHT(k);  drawFreeze(k);  drawGrowth(k);
    end

    function playLayers()
        if isempty(res) || running, return; end
        tgOut.SelectedTab = tabShape;
        for kk = 1:numel(res.layer)
            if ~isvalid(fig), return; end
            sld.Value = kk;  showLayer(kk);  drawnow;  pause(0.4);
        end
    end

    function lim = zoomBox(r, upTo)
        c = r.params.c*1e3;
        if strcmpi(r.params.shape, 'cylinder') || ~cbZoom.Value
            P = r.shapes{upTo};
            lim = [min(P(:, 1)) max(P(:, 1)) min(P(:, 2)) max(P(:, 2))]*c;
            pad = 0.08*max(lim(2) - lim(1), lim(4) - lim(3));
            lim = lim + [-pad pad -pad pad];  return
        end
        P = r.shapes{upTo};  C = r.clean;
        xm = min([P(:, 1); C(:, 1)]);
        % region of the shape near the leading edge plus all ice
        [xd, yd] = surfaceResample(C(:, 1), C(:, 2), 3000, 'le');
        th = arrayDist(P, [xd yd]);
        sel = P(:, 1) < xm + 0.06 | th > max(0.15*max(th), 1e-3);
        Q = P(sel, :);
        lim = [min(Q(:, 1)) max(Q(:, 1)) min(Q(:, 2)) max(Q(:, 2))]*c;
        w = max(lim(2) - lim(1), lim(4) - lim(3));
        cx = mean(lim(1:2));  cy = mean(lim(3:4));
        lim = [cx - 0.62*w, cx + 0.62*w, cy - 0.62*w, cy + 0.62*w];
    end

    function drawShape(ax, r, kSel)
        c = r.params.c*1e3;  nS = numel(r.shapes) - 1;
        cla(ax);  hold(ax, 'on');
        C = r.clean;
        if cbFill.Value && nS >= 1
            P = r.shapes{min(kSel, nS) + 1};
            patch(ax, P(:, 1)*c, P(:, 2)*c, [0.70 0.85 1.0], 'EdgeColor', 'none', ...
                'DisplayName', 'Ice');
            patch(ax, C(:, 1)*c, C(:, 2)*c, [0.85 0.85 0.85], 'EdgeColor', 'none', ...
                'HandleVisibility', 'off');
        end
        plot(ax, C(:, 1)*c, C(:, 2)*c, 'k-', 'LineWidth', 2, 'DisplayName', 'Clean');
        cols = jet(max(nS, 1));
        if cbAll.Value
            for j = 1:min(kSel, nS)
                S = r.shapes{j+1};
                plot(ax, S(:, 1)*c, S(:, 2)*c, '-', 'Color', cols(j, :), 'LineWidth', 1, ...
                    'DisplayName', sprintf('t = %.1f min', r.times(j+1)/60));
            end
        end
        if nS >= 1
            S = r.shapes{min(kSel, nS) + 1};
            plot(ax, S(:, 1)*c, S(:, 2)*c, '-', 'Color', [0 0.25 0.6], 'LineWidth', 2.2, ...
                'DisplayName', sprintf('Ice at t = %.1f min', r.times(min(kSel, nS) + 1)/60));
        end
        hold(ax, 'off');  axis(ax, 'equal');  grid(ax, 'on');  box(ax, 'on');
        lim = zoomBox(r, min(kSel, nS) + 1);
        xlim(ax, lim(1:2));  ylim(ax, lim(3:4));
        xlabel(ax, 'x (mm)');  ylabel(ax, 'y (mm)');
        legend(ax, 'Location', 'eastoutside');
        mass = r.massHist(min(kSel, nS) + 1)*1e3;
        geo = 'Cylinder';
        if strcmp(r.params.shape, 'naca'), geo = ['NACA ' r.params.naca]; end
        title(ax, sprintf(['%s  |  V = %g m/s, T = %g %sC, LWC = %g g/m^3, MVD = %g \\mum, ' ...
            '\\alpha = %g%s  |  ice %.0f g/m'], geo, ...
            r.params.V, r.params.Tinf, deg, r.params.LWC, r.params.MVD, r.params.alpha, deg, mass));
    end

    function drawTraj(k)
        ax = axTraj;  r = res;  c = r.params.c*1e3;
        cla(ax);  hold(ax, 'on');
        P = r.shapes{k};
        patch(ax, P(:, 1)*c, P(:, 2)*c, [0.8 0.8 0.8], 'EdgeColor', 'k');
        paths = r.layer(k).paths;
        for q = 1:numel(paths)
            plot(ax, paths{q}(:, 1)*c, paths{q}(:, 2)*c, '-', 'Color', [0 0.45 0.74], ...
                'LineWidth', 0.8);
        end
        hold(ax, 'off');  axis(ax, 'equal');  grid(ax, 'on');  box(ax, 'on');
        if cbFull.Value
            xlim(ax, [-3.1 1.2]*c);  ylim(ax, [-0.7 0.7]*c);
        else
            lim = zoomBox(r, k);
            xlim(ax, lim(1:2));  ylim(ax, lim(3:4));
        end
        xlabel(ax, 'x (mm)');  ylabel(ax, 'y (mm)');
        L = r.layer(k);
        title(ax, sprintf(['Droplet trajectories (layer %d): impingement limits s = %.1f / ' ...
            '+%.1f mm, E = %.3f'], k, L.slim(1)*c, L.slim(2)*c, L.E));
    end

    function drawBeta(k)
        ax = axBeta;  r = res;  c = r.params.c*1e3;  nL = numel(r.layer);
        cla(ax);  hold(ax, 'on');
        cols = jet(max(nL, 1));
        for j = 1:nL
            L = r.layer(j);
            lw = 1;  if j == k, lw = 2.5; end
            plot(ax, L.s*c, L.beta, '-', 'Color', cols(j, :), 'LineWidth', lw, ...
                'DisplayName', sprintf('layer %d', j));
        end
        hold(ax, 'off');  grid(ax, 'on');  box(ax, 'on');  legend(ax, 'Location', 'northeast');
        L = r.layer(k);
        xlim(ax, [min(L.slim(1)*c*1.4, -5) max(L.slim(2)*c*1.4, 5)]);
        xlabel(ax, 's from stagnation point (mm)   [ < 0 lower surface,  > 0 upper ]');
        ylabel(ax, 'Local collection efficiency \beta');
        title(ax, sprintf('\\beta(s) = dy_0/ds;  layer %d: \\beta_{max} = %.3f, E = %.3f', ...
            k, L.betaMax, L.E));
    end

    function drawHT(k)
        r = res;  c = r.params.c*1e3;  L = r.layer(k);  L1 = r.layer(1);
        sl = sRange(L, c);
        ax = axHT{1};  cla(ax);  hold(ax, 'on');
        plot(ax, L1.s*c, L1.h, 'k--', 'LineWidth', 1.2, 'DisplayName', 'Clean surface (layer 1)');
        plot(ax, L.s*c, L.h, 'r-', 'LineWidth', 2, 'DisplayName', sprintf('Layer %d', k));
        hold(ax, 'off');  grid(ax, 'on');  box(ax, 'on');  legend(ax, 'Location', 'best');
        xlim(ax, sl);  ylabel(ax, 'h (W/m^2K)');
        title(ax, sprintf(['Convective heat transfer coefficient (laminar Smith-Spalding, ' ...
            'turbulent for Re_s > %.3g)'], r.params.ReTr));
        ax = axHT{2};  cla(ax);  hold(ax, 'on');
        plot(ax, L1.s*c, L1.Ue/r.params.V, 'k--', 'LineWidth', 1.2, 'DisplayName', 'Clean');
        plot(ax, L.s*c, L.Ue/r.params.V, 'b-', 'LineWidth', 2, 'DisplayName', sprintf('Layer %d', k));
        hold(ax, 'off');  grid(ax, 'on');  box(ax, 'on');  legend(ax, 'Location', 'best');
        xlim(ax, sl);  xlabel(ax, 's from stagnation point (mm)');
        ylabel(ax, 'U_e / V_\infty');  title(ax, 'Edge velocity from the panel method');
    end

    function drawFreeze(k)
        r = res;  c = r.params.c*1e3;  L = r.layer(k);
        sl = sRange(L, c);
        ax = axFr{1};  cla(ax);  hold(ax, 'on');
        nPlot = L.n;  nPlot(L.mImp + L.mOut <= 0) = NaN;
        plot(ax, L.s*c, nPlot, 'b-', 'LineWidth', 2, 'DisplayName', 'Freezing fraction n');
        plot(ax, L.s*c, L.beta/max(L.betaMax, eps), ':', 'Color', [0.5 0.5 0.5], ...
            'LineWidth', 1.2, 'DisplayName', '\beta / \beta_{max}');
        hold(ax, 'off');  grid(ax, 'on');  box(ax, 'on');  legend(ax, 'Location', 'best');
        xlim(ax, sl);  ylim(ax, [-0.05 1.1]);  ylabel(ax, 'n (-)');
        title(ax, sprintf('Messinger freezing fraction, layer %d  (n = 1 rime, 0 < n < 1 glaze)', k));
        ax = axFr{2};  cla(ax);  hold(ax, 'on');
        plot(ax, L.s*c, L.Ts, 'r-', 'LineWidth', 2, 'DisplayName', 'Surface temperature T_s');
        plot(ax, L.s*c, L.Trec, 'k--', 'LineWidth', 1.2, 'DisplayName', 'Recovery temperature T_{rec}');
        plot(ax, sl, [0 0], 'c-', 'HandleVisibility', 'off');
        plot(ax, sl, r.params.Tinf*[1 1], 'k:', 'DisplayName', 'T_\infty');
        hold(ax, 'off');  grid(ax, 'on');  box(ax, 'on');  legend(ax, 'Location', 'best');
        xlim(ax, sl);  xlabel(ax, 's from stagnation point (mm)');
        ylabel(ax, ['T (' deg 'C)']);  title(ax, 'Surface energy balance temperature');
    end

    function drawGrowth(k)
        r = res;  c = r.params.c*1e3;  nL = numel(r.layer);
        ax = axGr{1};  cla(ax);  hold(ax, 'on');
        tm = r.times(1:nL+1)/60;
        coll = [0 cumsum([r.layer.collected])];
        plot(ax, tm, coll*1e3, 'k--o', 'LineWidth', 1.2, 'DisplayName', 'Water impinging (upper bound)');
        plot(ax, tm, r.massHist(1:nL+1)*1e3, 'b-o', 'LineWidth', 2, ...
            'MarkerFaceColor', 'b', 'DisplayName', 'Ice accreted');
        hold(ax, 'off');  grid(ax, 'on');  box(ax, 'on');  legend(ax, 'Location', 'northwest');
        xlabel(ax, 'Time (min)');  ylabel(ax, 'Mass per metre span (g/m)');
        title(ax, sprintf('Ice growth: %.0f%% of impinging water frozen', 100*r.freezeFrac));
        ax = axGr{2};  cla(ax);  hold(ax, 'on');
        cols = jet(max(nL, 1));
        for j = 1:nL
            L = r.layer(j);  dtm = (r.times(j+1) - r.times(j))/60;
            lw = 1;  if j == k, lw = 2.5; end
            plot(ax, L.s*c, L.thick*1e3/dtm, '-', 'Color', cols(j, :), 'LineWidth', lw, ...
                'DisplayName', sprintf('layer %d', j));
        end
        hold(ax, 'off');  grid(ax, 'on');  box(ax, 'on');  legend(ax, 'Location', 'northeast');
        xlim(ax, sRange(r.layer(k), c));
        xlabel(ax, 's from stagnation point (mm)');  ylabel(ax, 'Ice growth rate (mm/min)');
        title(ax, 'Local ice growth rate  m_{ice} / \rho_{ice}');
    end

    function sl = sRange(L, c)
        iced = L.mIce > 0 | L.beta > 0;
        if any(iced)
            sl = [min(L.s(iced)), max(L.s(iced))]*c;
            w = sl(2) - sl(1);  sl = sl + [-0.25 0.25]*max(w, 5);
        else
            sl = [-50 50];
        end
    end

    function writeSummary()
        r = res;  p = r.params;  L1 = r.layer(1);
        geo = 'Circular cylinder';
        if strcmp(p.shape, 'naca'), geo = ['NACA ' p.naca]; end
        Lines = {sprintf('CASE: %s', p.name), ...
            sprintf('%s, c = %.4g m, alpha = %g deg, %d panels', geo, p.c, p.alpha, p.nPanels), ...
            sprintf('V = %g m/s, T = %g degC, LWC = %g g/m3, MVD = %g um, p = %.1f kPa, t = %.2f min', ...
                p.V, p.Tinf, p.LWC, p.MVD, p.pinf/1e3, p.time/60), ...
            sprintf('%d layers, %d droplets/band, Re_tr = %.3g, density: %s', ...
                p.nLayers, p.nDrop, p.ReTr, p.density), '', ...
            'DROPLETS (layer 1, clean surface)', ...
            sprintf('  Stokes number (chord) %.4g, droplet Re %.4g', r.Stk, r.ReDrop), ...
            sprintf('  Overall collection efficiency E = %.4f, beta_max = %.4f', r.E, r.betaMax), ...
            sprintf('  Impingement limits: lower %.2f mm, upper %.2f mm (from stagnation)', ...
                r.slim(1)*1e3, r.slim(2)*1e3), ...
            sprintf('  Check: integral of beta vs droplet flux band, error %.1e', r.betaIntegralErr), '', ...
            'HEAT TRANSFER & FREEZING (layer 1)', ...
            sprintf('  Stagnation: h = %.0f W/m2K, Ts = %.2f degC, n = %.3f', L1.hStag, ...
                L1.TsStag, L1.nStag), ...
            sprintf('  Regime: %s', r.regimeName), '', ...
            sprintf('RESULTS AFTER %.2f min', r.times(end)/60), ...
            sprintf('  Ice mass                %.2f g per m span', r.iceMass*1e3), ...
            sprintf('  Max ice thickness       %.2f mm', r.maxThick*1e3), ...
            sprintf('  Ice cross-section area  %.1f mm^2', r.iceArea_m2*1e6), ...
            sprintf('  Mean density (mass/area) %.0f kg/m3', r.meanRho), ...
            sprintf('  Water impinging %.2f g/m = ice %.2f + evaporated %.2f + shed %.2f', ...
                r.water.collected*1e3, r.water.ice*1e3, r.water.evap*1e3, r.water.shed*1e3), ...
            sprintf('  Mass balance error %.1e,  frozen fraction %.3f', r.massBalanceErr, r.freezeFrac), ...
            sprintf('  Inviscid Cl: clean %.3f -> iced %.3f (panel method)', L1.Cl, r.layer(end).Cl), ...
            sprintf('  Wall time %.1f s', r.wallTime)};
        txtSum.Value = Lines;
    end

%% =======================================================================
%%                         sweep, export
%% =======================================================================
    function suggestValues()
        sug = {'-30 -20 -15 -10 -6 -3', '40 60 80 100 120', '0.2 0.4 0.6 0.8 1.0', ...
               '10 15 20 30 40', '2 5 10 15 20', '0 2 4 6 8', '0.3 0.5 1 1.5 2', '1 2 3 5 8'};
        efSwVal.Value = sug{strcmp(sweepPars, ddSwPar.Value)};
    end

    function runSweep()
        if running, return; end
        try
            base = readParams();
            vals = str2num(['[' efSwVal.Value ']']); %#ok<ST2NM>
            if isempty(vals), error('Could not read the list of values.'); end
        catch ME
            uialert(fig, ME.message, 'Sweep input');  return
        end
        par = ddSwPar.Value;
        dlg = uiprogressdlg(fig, 'Title', 'Parametric sweep', 'Message', 'Starting ...', ...
            'Cancelable', 'on');
        setRunning(true);
        runs = {};  vUsed = [];
        try
            for q = 1:numel(vals)
                if dlg.CancelRequested, break; end
                dlg.Message = sprintf('%s = %g  (run %d of %d)', par, vals(q), q, numel(vals));
                dlg.Value = (q - 1)/numel(vals);
                p = applySweep(base, par, vals(q));
                r = simulateIcing(p);
                for j = 1:numel(r.layer), r.layer(j).paths = {}; end
                runs{end+1} = r; %#ok<AGROW>
                vUsed(end+1) = vals(q); %#ok<AGROW>
            end
        catch ME
            close(dlg);  setRunning(false);  uialert(fig, ME.message, 'Sweep failed');  return
        end
        close(dlg);  setRunning(false);
        sweep = struct('parameter', par, 'values', vUsed);
        sweep.runs = runs;
        assignin('base', 'iceSweep', sweep);
        tgOut.SelectedTab = tabSw;
        plotSweep();
        setStatus({sprintf('Sweep finished: %d runs of "%s".', numel(runs), par), ...
            'Saved to the workspace variable "iceSweep".'});
    end

    function p = applySweep(p, par, v)
        switch par
            case sweepPars{1}, p.Tinf = v;
            case sweepPars{2}, p.V = v;
            case sweepPars{3}, p.LWC = v;
            case sweepPars{4}, p.MVD = v;
            case sweepPars{5}, p.time = v*60;
            case sweepPars{6}, p.alpha = v;
            case sweepPars{7}, p.c = v;
            case sweepPars{8}, p.nLayers = round(v);
        end
    end

    function m = metricOf(r, metric)
        switch metric
            case sweepMet{1}, m = r.iceMass*1e3;
            case sweepMet{2}, m = r.maxThick*1e3;
            case sweepMet{3}, m = r.nStag;
            case sweepMet{4}, m = r.E;
            case sweepMet{5}, m = r.freezeFrac;
            case sweepMet{6}, m = r.iceArea_m2*1e6;
        end
    end

    function plotSweep()
        if isempty(sweep) || isempty(sweep.runs), return; end
        nR = numel(sweep.runs);  cols = jet(max(nR, 2));
        ax = axSw{1};  cla(ax);  hold(ax, 'on');
        r0 = sweep.runs{1};  c0 = r0.params.c*1e3;
        plot(ax, r0.clean(:, 1)*c0, r0.clean(:, 2)*c0, 'k-', 'LineWidth', 2, 'DisplayName', 'Clean');
        box0 = [Inf -Inf Inf -Inf];
        for q = 1:nR
            r = sweep.runs{q};  c = r.params.c*1e3;  S = r.shapes{end};
            plot(ax, S(:, 1)*c, S(:, 2)*c, '-', 'Color', cols(q, :), 'LineWidth', 1.5, ...
                'DisplayName', sprintf('%g', sweep.values(q)));
            lb = zoomBox(r, numel(r.shapes));
            box0 = [min(box0(1), lb(1)) max(box0(2), lb(2)) min(box0(3), lb(3)) max(box0(4), lb(4))];
        end
        hold(ax, 'off');  axis(ax, 'equal');  grid(ax, 'on');  box(ax, 'on');
        xlim(ax, box0(1:2));  ylim(ax, box0(3:4));
        lg = legend(ax, 'Location', 'eastoutside');
        try, lg.Title.String = shortName(sweep.parameter); catch, end
        xlabel(ax, 'x (mm)');  ylabel(ax, 'y (mm)');  title(ax, 'Final ice shapes');
        metric = ddSwMet.Value;  mv = zeros(1, nR);
        for q = 1:nR, mv(q) = metricOf(sweep.runs{q}, metric); end
        ax = axSw{2};  cla(ax);
        plot(ax, sweep.values, mv, '-o', 'LineWidth', 1.8, 'MarkerFaceColor', [0 0.45 0.74]);
        grid(ax, 'on');  box(ax, 'on');
        xlabel(ax, sweep.parameter, 'Interpreter', 'none');
        ylabel(ax, metric, 'Interpreter', 'none');  title(ax, metric, 'Interpreter', 'none');
    end

    function exportSweep()
        if isempty(sweep), uialert(fig, 'Run a sweep first.', 'No sweep'); return; end
        [f, pth] = uiputfile('*.csv', 'Export sweep', 'iceSweep.csv');
        figure(fig);
        if isequal(f, 0), return; end
        fid = fopen(fullfile(pth, f), 'w');
        fprintf(fid, 'value,ice_mass_g_per_m,max_thickness_mm,n_stagnation,E,frozen_fraction,ice_area_mm2,regime\n');
        for q = 1:numel(sweep.runs)
            r = sweep.runs{q};
            fprintf(fid, '%g,%g,%g,%g,%g,%g,%g,%s\n', sweep.values(q), r.iceMass*1e3, ...
                r.maxThick*1e3, r.nStag, r.E, r.freezeFrac, r.iceArea_m2*1e6, r.regimeName);
        end
        fclose(fid);
        setStatus({['Sweep exported to ' fullfile(pth, f)]});
    end

    function exportResults()
        if isempty(res), uialert(fig, 'Run a case first.', 'No results'); return; end
        [f, pth] = uiputfile({'*.mat', 'MAT-file (full results)'; ...
            '*.csv', 'CSV (final ice shape, x and y in mm)'}, 'Export', 'iceResults.mat');
        figure(fig);
        if isequal(f, 0), return; end
        file = fullfile(pth, f);  [~, ~, ext] = fileparts(file);
        if strcmpi(ext, '.csv')
            S = res.shapes{end}*res.params.c*1e3;
            fid = fopen(file, 'w');  fprintf(fid, 'x_mm,y_mm\n');
            fprintf(fid, '%.5f,%.5f\n', S');  fclose(fid);
        else
            iceResults = res; %#ok<NASGU>
            save(file, 'iceResults');
        end
        setStatus({['Exported to ' file]});
    end

    function savePlot()
        sel = tgOut.SelectedTab;
        map = {tabShape, pnlShape; tabTraj, pnlTraj; tabBeta, pnlBeta; tabHT, pnlHT; ...
               tabFr, pnlFr; tabGr, pnlGr; tabSw, pnlSw};
        target = [];
        for q = 1:size(map, 1)
            if sel == map{q, 1}, target = map{q, 2}; end
        end
        if isempty(target), uialert(fig, 'Select a plot tab first.', 'Save plot'); return; end
        [f, pth] = uiputfile({'*.png'; '*.pdf'}, 'Save plot', 'ice_figure.png');
        figure(fig);
        if isequal(f, 0), return; end
        file = fullfile(pth, f);
        try
            exportgraphics(target, file, 'Resolution', 300, 'BackgroundColor', 'white');
        catch
            try
                axs = findobj(target, 'Type', 'axes');
                exportgraphics(axs(end), file, 'Resolution', 300);
            catch ME
                uialert(fig, ['Could not export: ' ME.message], 'Save plot');  return
            end
        end
        setStatus({['Plot saved to ' file]});
    end

    function setStatus(lines)
        if isvalid(fig), txtStatus.Value = lines; end
    end

    function onClose(~, ~)
        stopReq = true;  delete(fig);
    end
end

%% ===================================================== local functions ==
function s = onoff(tf)
if tf, s = 'on'; else, s = 'off'; end
end

function s = regimeText(reg)
nr = nnz(reg == 1);  ng = nnz(reg == 2);
s = sprintf('%d rime panels, %d glaze panels', nr, ng);
end

function s = shortName(par)
k = strfind(par, ' (');
if isempty(k), s = par; else, s = par(1:k(1)-1); end
end

function d = arrayDist(P, C)
% distance from each point of P to the nearest point of polyline C
d = zeros(size(P, 1), 1);
for i = 1:size(P, 1)
    d(i) = sqrt(min((C(:, 1) - P(i, 1)).^2 + (C(:, 2) - P(i, 2)).^2));
end
end
