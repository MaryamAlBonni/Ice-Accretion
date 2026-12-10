function ICE_Lab_Expanded(cfg)
%% Ice Accretion on NACA 0012 Airfoil
%% Mini Project for MECH452 - Heat transfer course done by Maryam AlBonni and Isa Althawadi
% Rime-only; fixed geometry and constant material properties.
% NASA reference inputs retained from the supplied project script.
% All quantities are in SI units unless explicitly marked otherwise
% Launch with defaults, or with settings supplied by the dashboard.
if nargin == 0
  cfg = [1,30,-20,0.60,20,101.325,1000];
end
%% Step 1: Geometry and Inputs
%% A. Geometry
chord = 1.0;                     % m, nose to trailing edge
thicknessRatio = 0.12;           % 12% maximum thickness, zero camber
AoA = 0;                         % angle of attack [deg]
dropletDiameter_um = 20;         % assumed representative droplet diameter [um]
dropletDiameter = dropletDiameter_um * 1e-6; % [m]
r_LE = 1.1019 * thicknessRatio^2 * chord;
D_LE = 2*r_LE;
% NACA four-digit geometry; https://ntrs.nasa.gov/citations/19760003945
N = 500;                         % Number of coordinate points
[x,yt] = nacaGeometry(chord,N);
y_upper = yt;
y_lower = -yt;
%% B. Parametric Study Ranges
% Exposure time [s]
time_s = 0:1:1000;
% Airspeed [m/s]
% Restricted to Poinsatte's experimental Reynolds number range
% Source: NASA, Poinsatte (1990)
speedValues = 15:1:56;
% Liquid water content [g/m^3]
lwcValues = 0.2:0.05:1.5;
% Ambient temperature [deg C]
temperatureValues = -2:-0.5:-20;
% Baseline conditions
baseSpeed = 30;           % m/s
baseLWC = 0.60;           % g/m^3
baseTemperature = -20;    % deg C
% Atmospheric conditions
Pinf = 101325;            % Pa
RH = 1.0;                 % Relative humidity [-]
%% C. Material Properties
%all taken from the textbook
% Air at T = 263.15 K (-10 deg C)
rhoAir = 1.3333;          % kg/m^3
muAir = 16.6175e-6;       % Pa.s
kAir = 0.023352;          % W/(m.K)
PrAir = 0.7166;           % Prandtl number
cpAir = 1006.263;         % J/(kg.K)
% Liquid water at T = 273.15 K
rhoWater = 1000;          % kg/m^3
cpWater = 4217;           % J/(kg.K)
% Ice at T = 273 K
cpIce = 2040;             % J/(kg.K)
rhoIce = 920;             % kg/m^3
% Latent heats since we're considering sublimation
latentHeat = 334e3;       % J/kg, fusion
latentEvap = 2502e3;      % J/kg, evaporation
latentSub = latentHeat + latentEvap;
freezingTemperature = 0;  % deg C
% Mass diffusivity
Dref = 2.6e-5;            % m^2/s
Tref = 298;               % K
Pref = 101325;            % Pa
% Specific gas constant for water vapor
Rv = 461.5;               % J/(kg.K)
%% Step 2: Numerical Model - Mass and Energy Balance
%% A. Environmental Inputs
% Settings: chord, speed, temperature, LWC, MVD, pressure, duration.
chord = cfg(1); V = cfg(2); Tinf = cfg(3);
LWC = cfg(4)/1000; dropletDiameter_um = cfg(5);
dropletDiameter = dropletDiameter_um*1e-6;
cfg(6) = 101.325; Pinf = 101325; duration = cfg(7);
time_s = [0 duration]; AoA = 0;
% Keep the original reference temperature properties; scale density with pressure.
rhoAir = rhoAir*Pinf/101325;
r_LE = 1.1019*thicknessRatio^2*chord; D_LE = 2*r_LE;
[x,yt] = nacaGeometry(chord,N); y_upper = yt; y_lower = -yt;
Tinf_K = Tinf+273.15;
%% B–G. Solve the main case using the shared numerical model
% Shared material properties and atmospheric assumptions
modelProps.rhoAir = rhoAir;
modelProps.muAir = muAir;
modelProps.kAir = kAir;
modelProps.PrAir = PrAir;
modelProps.cpAir = cpAir;
modelProps.rhoWater = rhoWater;
modelProps.cpWater = cpWater;
modelProps.cpIce = cpIce;
modelProps.latentHeat = latentHeat;
modelProps.latentSub = latentSub;
modelProps.freezingTemperature = freezingTemperature;
modelProps.Dref = Dref;
modelProps.Tref = Tref;
modelProps.Pref = Pref;
modelProps.Pinf = Pinf;
modelProps.RH = RH;
modelProps.Rv = Rv;
[inputOK,inputMessage] = checkInputs(cfg,modelProps);
if ~inputOK, error('%s',inputMessage); end
mainResult = solveRimeCase(chord,D_LE,V,LWC,Tinf,dropletDiameter,modelProps);
% Retain the original variable names for the existing dashboard
Re_chord = mainResult.Re_chord;
Re = mainResult.Re;
Nu = mainResult.Nu;
nu = mainResult.nu;
recoveryFactor = mainResult.recoveryFactor;
Trec = mainResult.Trec;
Re_d = mainResult.Re_d;
K = mainResult.K;
K0 = mainResult.K0;
Tfilm = mainResult.Tfilm;
D_AB = mainResult.D_AB;
Sc = mainResult.Sc;
Sh = mainResult.Sh;
Le = mainResult.Le;
hm = mainResult.hm;
rho_v_s = mainResult.rho_v_s;
rho_v_inf = mainResult.rho_v_inf;
m_imp = mainResult.m_imp;
sublimationFlux = mainResult.sublimationFlux;
m_ice = mainResult.m_ice;
freezingFraction = mainResult.freezingFraction;
massResidual = mainResult.massResidual;
energyResidual = mainResult.energyResidual;
icingCondition = mainResult.icingCondition;
Ts = mainResult.Ts;
hc = mainResult.hc;
beta = mainResult.beta;
Tf = mainResult.Tf;
q_freeze = mainResult.q_freeze;
q_KE = mainResult.q_KE;
q_aero = mainResult.q_aero;
q_ice_sens = mainResult.q_ice_sens;
q_conv = mainResult.q_conv;
q_imp = mainResult.q_imp;
q_sub = mainResult.q_sub;
energyBalance = mainResult.energyBalance;
residualAtZero = mainResult.residualAtZero;

%% STEP 3 - NASA EXPERIMENTAL VALIDATION

%% A. NASA Experimental Inputs

% Anderson and Tsao (2005)
% Evaluation and Validation of the Messinger Freezing Fraction
% NASA/CR-2005-213852
% Table I, Figure 2(c)
% Experimental run: 21 March 2001, Run 4

% Airfoil geometry

chord_NASA = 0.533;                  % m
thicknessRatio_NASA = 0.12;
AoA_NASA = 0;                        % deg

% Leading-edge radius and diameter

r_LE_NASA = 1.1019 * ...
    thicknessRatio_NASA^2 * chord_NASA;

D_LE_NASA = 2*r_LE_NASA;

% Environmental conditions

V_NASA = 66.8;                       % m/s
Tinf_NASA = -26.1;                   % deg C
LWC_NASA = 0.997e-3;                 % kg/m^3
d_NASA = 40e-6;                      % m
time_NASA = 438;                     % s

% Table I - 21 March 2001, Run 4

% Experimentally derived freezing fraction
ne_exp = 0.957;

% Measured stagnation-point ice thickness [m]
delta_exp = 26.1e-3;

% Analytical references are excluded from validation.
% NaN values retain compatibility with thermalDiagnostic.
beta_exp = NaN;
na_exp = NaN;


%% B. Independent Numerical Simulation

% Use the same material properties and mathematical
% equations as the main computational model.

nasaProps = modelProps;

nasaProps.Pinf = 101325;
nasaProps.rhoAir = 1.3333;

% Solve NASA's experimental conditions using our model.
% Poinsatte's correlation remains unchanged.

nasaResult = solveRimeCase(...
    chord_NASA,...
    D_LE_NASA,...
    V_NASA,...
    LWC_NASA,...
    Tinf_NASA,...
    d_NASA,...
    nasaProps);


%% C. Thermal Validation Diagnostics

nasaCase = thermalDiagnostic(...
    nasaResult,...
    chord_NASA,...
    V_NASA,...
    Tinf_NASA,...
    LWC_NASA,...
    d_NASA,...
    time_NASA,...
    beta_exp,...
    na_exp,...
    ne_exp,...
    delta_exp,...
    rhoIce);



%% D. Experimental Validation - Percentage Differences

% Compare the independently calculated diagnostic
% freezing fraction against NASA's experimentally
% derived freezing fraction.

nasaCase.errorFreezingExperimental = ...
    abs(nasaCase.fDiagnostic-ne_exp)/ne_exp*100;


% Conditional ice thickness comparison
% Complete freezing is assumed.
% Sublimation is neglected.

nasaCase.errorThicknessConditional = ...
    abs(nasaCase.deltaConditional-delta_exp)...
    /delta_exp*100;


% Full coupled thermal-model thickness comparison
% Only available when a valid rime solution exists.

if isfinite(nasaCase.deltaFull)

    nasaCase.errorThicknessFull = ...
        abs(nasaCase.deltaFull-delta_exp)...
        /delta_exp*100;

else

    nasaCase.errorThicknessFull = NaN;

end


% Normalized ice thickness

nasaCase.normalizedThicknessReference = ...
    delta_exp/chord_NASA;

nasaCase.normalizedThicknessConditional = ...
    nasaCase.deltaConditional/chord_NASA;

nasaCase.normalizedThicknessFull = ...
    nasaCase.deltaFull/chord_NASA;


%% E. Reynolds Number Applicability

nasaCase.ReMin = 1.20e6;
nasaCase.ReMax = 4.52e6;

nasaCase.ReValid = ...
    nasaResult.Re_chord >= nasaCase.ReMin && ...
    nasaResult.Re_chord <= nasaCase.ReMax;


%% F. Thermal Sensitivity Analysis

% Net cooling affected by the heat and mass
% transfer coefficients.

nasaCase.transferCooling = ...
    nasaCase.q(5) + ...
    nasaCase.q(7) - ...
    nasaCase.q(3);


% Calculate the multiplier required to reach
% the complete-freezing boundary.

if nasaCase.transferCooling > 0

    nasaCase.criticalMultiplier = max(1,...
        1+nasaCase.residual/...
        nasaCase.transferCooling);

else

    nasaCase.criticalMultiplier = NaN;

end


nasaCase.requiredIncrease = ...
    (nasaCase.criticalMultiplier-1)*100;


nasaCase.criticalHc = ...
    nasaResult.hc*nasaCase.criticalMultiplier;


%% G. Baseline Thermal Diagnostics

% Retained for compatibility with the main dashboard.
% Not displayed in the NASA validation comparison.

baselineCase = thermalDiagnostic(...
    mainResult,...
    chord,...
    V,...
    Tinf,...
    LWC,...
    dropletDiameter,...
    max(time_s),...
    NaN,...
    NaN,...
    NaN,...
    NaN,...
    rhoIce);
%% Step 4. Interactive Dashboard
%% H. ICE LAB - Interactive Dashboard
iceLabDashboard(x,V,LWC,Tinf,Ts,hc,beta,...
  Re_chord,Re,Nu,nu,recoveryFactor,Trec,Re_d,K,K0,...
  Tfilm,D_AB,Sc,Sh,Le,hm,rho_v_s,rho_v_inf,...
  m_imp,sublimationFlux,m_ice,freezingFraction,...
  massResidual,energyResidual,icingCondition,...
  rhoIce,latentHeat,latentSub,cpIce,cpWater,Tf,...
  q_freeze,q_KE,q_aero,q_ice_sens,...
  q_conv,q_imp,q_sub,energyBalance,...
  D_LE,kAir,PrAir,rhoAir,muAir,cpAir,...
  Dref,Tref,Pref,Pinf,...
  nasaCase,baselineCase,modelProps,cfg);
end % ICE_Lab entry point
%% H.1 Dashboard Function
function iceLabDashboard(x,V,LWC,Tinf,Ts,hc,beta,...
  Re_chord,Re,Nu,nu,recoveryFactor,Trec,Re_d,K,K0,...
  Tfilm,D_AB,Sc,Sh,Le,hm,rho_v_s,rho_v_inf,...
  m_imp,sublimationFlux,m_ice,freezingFraction,...
  massResidual,energyResidual,icingCondition,...
  rhoIce,latentHeat,latentSub,cpIce,cpWater,Tf,...
  q_freeze,q_KE,q_aero,q_ice_sens,...
  q_conv,q_imp,q_sub,energyBalance,...
  D_LE,kAir,PrAir,rhoAir,muAir,cpAir,...
  Dref,Tref,Pref,Pinf,...
  nasaCase,baselineCase,modelProps,cfg)
duration = cfg(7);
% Dashboard colour palette
navy = [0.08 0.18 0.29];
blue = [0.09 0.39 0.59];
ice = [0.55 0.84 0.96];
light = [0.93 0.96 0.98];
red = [0.75 0.32 0.19];
green = [0.12 0.50 0.33];
white = [1 1 1];
cardWhite = white;
paleBlue = [0.92 0.96 0.99];
muted = [0.35 0.47 0.57];
mutedBlue = muted;
grey = [0.58 0.64 0.69];
orange = [0.74 0.45 0.19];
% Check validity of numerical solution
validSolution = isfinite(Ts);
growing = validSolution && isfinite(m_ice) && m_ice > 0;
if validSolution
  Tplot = Ts;
else
  Tplot = Tf;
end
% Ice growth rate [m/s]
if growing
  growthRate = m_ice/rhoIce;
else
  growthRate = 0;
end
% Main dashboard window
fig = uifigure('Name','ICE LAB | NACA 0012',...
  'Position',[40 40 1280 800],...
  'Color',light);
main = uigridlayout(fig,[3 1]);
main.RowHeight = {58,40,'1x'};
main.BackgroundColor = light;
% Project title
uilabel(main,...
  'Text','ICE LAB  |  NACA 0012',...
  'FontSize',28,...
  'FontWeight','bold',...
  'FontColor',navy);
% Project details and environmental conditions
uilabel(main,...
  'Text',sprintf(['MECH452 | Maryam AlBonni & Isa Althawadi    |    ' ...
  'c = %.3g m | V = %.1f m/s | LWC = %.2f g/m^3 | Tinf = %.1f C'],...
  cfg(1),V,LWC*1000,Tinf),...
  'FontSize',14,...
  'FontColor',blue);
% Dashboard navigation tabs
tabs = uitabgroup(main);
inputTab = uitab(tabs,'Title','Study Inputs');
overviewTab = uitab(tabs,...
  'Title','Overview');
transferTab = uitab(tabs,...
  'Title','Heat & Mass Transfer');
massTab = uitab(tabs,...
  'Title','Mass Conservation');
energyTab = uitab(tabs,...
  'Title','Energy Conservation');
resultsTab = uitab(tabs,...
  'Title','Results Table');
validationTab = uitab(tabs,...
  'Title','NASA Validation');
paramTab = uitab(tabs,'Title','Parametric Study');
makeInputPanel(inputTab,cfg,modelProps,@applyInputs,navy,blue,light);
refreshParametric = makeParametricPanel(paramTab,cfg,modelProps,rhoIce,navy,blue,light);
tabs.SelectedTab = inputTab;
%% H.2 Overview - Time-Dependent Ice Accretion
ov = uigridlayout(overviewTab,[4 4]);
ov.RowHeight = {35,90,'1x',230};
ov.ColumnWidth = {'1x','1x','1x','1x'};
ov.BackgroundColor = light;
% Display icing condition
status = uilabel(ov,...
  'Text',icingCondition,...
  'FontWeight','bold',...
  'FontSize',16);
status.Layout.Row = 1;
status.Layout.Column = [1 4];
if growing
  status.FontColor = green;
else
  status.FontColor = red;
end
% Main numerical result cards
thicknessLabel = resultCard(ov,2,1,...
  'Ice thickness',...
  '\delta(t) = m''''_{ice} t / \rho_{ice}',...
  0,'mm',blue);
resultCard(ov,2,2,...
  'Surface temperature',...
  'T_s',Ts,'deg C',blue);
resultCard(ov,2,3,...
  'Collection efficiency',...
  '\beta_0',beta*100,'%',blue);
resultCard(ov,2,4,...
  'Net growth rate',...
  'm''''_{ice} / \rho_{ice}',...
  iceValue(growing,growthRate*1000),'mm/s',blue);
%% Airfoil Simulation
% Full airfoil view
ax = uiaxes(ov);
ax.Layout.Row = 3;
ax.Layout.Column = [1 2];
% Magnified leading-edge view
zoomAx = uiaxes(ov);
zoomAx.Layout.Row = 3;
zoomAx.Layout.Column = [3 4];
% Chord length
c = max(x)-min(x);
% Common geometry generator, with cosine spacing near the nose
[xx,y,nx,ny] = nacaGeometry(c,500);
X = xx/c;
% Assumed spatial ice distribution
% Maximum thickness at the stagnation point
% Gradually decreases towards 12% of the chord
% This is an illustrative spatial envelope, not a CFD solution.
shapeFactor = max(0,1-X/0.12).^2;
% Construct closed airfoil geometry
foilX = [xx fliplr(xx)];
foilY = [y -fliplr(y)];
% Create both airfoil plots
axesList = [ax zoomAx];
icePatch = gobjects(1,2);
for j = 1:2
  a = axesList(j);
  hold(a,'on');
  % Ice layer
  icePatch(j) = patch(a,...
      foilX,foilY,ice,...
      'EdgeColor',blue,...
      'FaceAlpha',0.85);
  % Clean airfoil
  patch(a,...
      foilX,foilY,[0.89 0.92 0.95],...
      'EdgeColor',navy,...
      'LineWidth',1.3);
  % Stagnation point
  plot(a,0,0,'.',...
      'Color',red,...
      'MarkerSize',15);
  axis(a,'equal');
  grid(a,'on');
  box(a,'on');
  xlabel(a,'Chordwise position (m)');
  ylabel(a,'Height (m)');
end
% Maximum ice thickness at selected duration
maxDelta = growthRate*duration;
% Full airfoil plot limits
xlim(ax,[-max(0.05*c,1.2*maxDelta) 1.03*c]);
ylim(ax,[-0.10*c-maxDelta 0.10*c+maxDelta]);
title(ax,'Live Airfoil - Ice Accretion');
% Leading-edge magnified plot limits
xlim(zoomAx,[-max(0.012*c,1.2*maxDelta) 0.12*c]);
ylim(zoomAx,[-0.065*c-maxDelta 0.065*c+maxDelta]);
title(zoomAx,'Leading-Edge Detail');
%% Simulation Controls
bottom = uigridlayout(ov,[1 2]);
bottom.Layout.Row = 4;
bottom.Layout.Column = [1 4];
bottom.ColumnWidth = {'1x','1x'};
controls = uigridlayout(bottom,[4 4]);
controls.RowHeight = {30,65,33,'1x'};
controls.ColumnWidth = {'1x','1x','1x','1x'};
% Simulation time display
timeLabel = uilabel(controls,...
  'Text',sprintf('Exposure: 0 / %g s',duration),...
  'FontWeight','bold',...
  'FontSize',17,...
  'FontColor',navy);
timeLabel.Layout.Row = 1;
timeLabel.Layout.Column = [1 4];
% Exposure time slider
slider = uislider(controls,...
  'Limits',[0 duration],...
  'Value',0,...
  'MajorTicks',linspace(0,duration,5),...
  'MajorTickLabels',arrayfun(@(z)sprintf('%.4g',z),linspace(0,duration,5),'UniformOutput',false),...
  'MinorTicks',[]);
slider.Layout.Row = 2;
slider.Layout.Column = [1 4];
% Play button
play = uibutton(controls,...
  'Text','Play',...
  'BackgroundColor',blue,...
  'FontColor','white');
play.Layout.Row = 3;
play.Layout.Column = 1;
% Pause button
pauseButton = uibutton(controls,...
  'Text','Pause');
pauseButton.Layout.Row = 3;
pauseButton.Layout.Column = 2;
% Restart button
restart = uibutton(controls,...
  'Text','Restart');
restart.Layout.Row = 3;
restart.Layout.Column = 3;
% Playback speed
speed = uidropdown(controls,...
  'Items',{'10x','25x','50x','100x'},...
  'ItemsData',[10 25 50 100],...
  'Value',50);
speed.Layout.Row = 3;
speed.Layout.Column = 4;
% Simulation assumption
note = uilabel(controls,...
  'Text',['Playback starts automatically when this tab opens. ' ...
  'Ice thickness is calculated; spatial ice shape is illustrative.'],...
  'WordWrap','on',...
  'FontColor',navy);
note.Layout.Row = 4;
note.Layout.Column = [1 4];
%% Ice Growth History Plot
chart = uiaxes(bottom);
hold(chart,'on');
% Predicted ice growth over the full exposure duration
forecastLine = plot(chart,[0 duration],[0 maxDelta*1000],...
  '--',...
  'Color',ice,...
  'LineWidth',2);
% Actual elapsed simulation
growthLine = plot(chart,0,0,...
  'Color',blue,...
  'LineWidth',2.5);
% Current simulation point
growthDot = plot(chart,0,0,'o',...
  'MarkerFaceColor',blue,...
  'MarkerEdgeColor','white');
xlim(chart,[0 duration]);
ylim(chart,[0 max(1,maxDelta*1100)]);
grid(chart,'on');
title(chart,'Ice Growth History');
xlabel(chart,'Exposure time (s)');
ylabel(chart,'Ice thickness (mm)');
%% H.3 Heat and Mass Transfer - Redesigned Dashboard
% Scrollable dashboard
tr = uigridlayout(transferTab,[21 2]);
tr.Scrollable = 'on';
tr.BackgroundColor = light;
tr.ColumnWidth = {'1x','1x'};
tr.RowHeight = {...
  55,...       % Section heading
  195,...      % Reynolds number
  25,...       % Arrow
  195,...      % Nusselt number
  25,...       % Arrow
  195,...      % Convection coefficient
  45,...       % Recovery heading
  195,...      % Recovery cards
  45,...       % Mass transfer heading
  195,...      % Film temperature
  25,...       % Arrow
  195,...      % Mass diffusivity
  25,...       % Arrow
  195,...      % Schmidt number
  25,...       % Arrow
  195,...      % Sherwood number
  25,...       % Arrow
  195,...      % Mass transfer coefficient
  45,...       % Supporting parameters heading
  195,...      % Supporting parameters
  30};         % Footer
tr.Padding = [20 15 20 15];
tr.RowSpacing = 10;
tr.ColumnSpacing = 12;
%% Section Titles
headingRows = [1 7 9 19];
headingNames = {
  '01  |  FORCED CONVECTION'
  '02  |  AERODYNAMIC RECOVERY'
  '03  |  CONVECTIVE MASS TRANSFER'
  '04  |  SUPPORTING PARAMETERS'
  };
for i = 1:4
  heading = uilabel(tr,...
      'Text',headingNames{i},...
      'FontName','Arial',...
      'FontSize',19,...
      'FontWeight','bold',...
      'FontColor',navy);
  heading.Layout.Row = headingRows(i);
  heading.Layout.Column = [1 2];
end
%% Directional Arrows
arrowRows = [3 5 11 13 15 17];
for i = 1:length(arrowRows)
  arrow = uilabel(tr,...
      'Text','↓',...
      'FontSize',24,...
      'FontWeight','bold',...
      'FontColor',blue,...
      'HorizontalAlignment','center');
  arrow.Layout.Row = arrowRows(i);
  arrow.Layout.Column = [1 2];
end
%% Equation Card Titles
transferNames = {
  'Leading-edge Reynolds number'
  'Stagnation-point Nusselt number'
  'Convective heat transfer coefficient'
  'Recovery factor'
  'Recovery temperature'
  'Film temperature'
  'Mass diffusivity'
  'Schmidt number'
  'Sherwood number'
  'Mass transfer coefficient'
  'Chord-based Reynolds number'
  'Kinematic viscosity'
  };
%% Governing Equations
transferEq = {
  'Re_D = \rho_a V D_{LE} / \mu_a'
  'Nu_0 = 1.10 Re_D^{0.472}'
  'h_c = Nu_0 k_a / D_{LE}'
  'r_f = Pr^{1/3}'
  'T_{rec} = T_\infty + r_f V^2/(2c_{p,a})'
  'T_{film} = (T_s + T_\infty)/2 + 273.15'
  'D_{AB} = D_{ref}(T_{film}/T_{ref})^{1.75}(P_{ref}/P_\infty)'
  'Sc = \nu / D_{AB}'
  'Sh = Nu_0 (Sc/Pr)^{1/3}'
  'h_m = Sh D_{AB}/D_{LE}'
  'Re_c = \rho_a Vc/\mu_a'
  '\nu = \mu_a/\rho_a'
  };
%% Numerical Results
transferResults = [
  Re
  Nu
  hc
  recoveryFactor
  Trec
  Tfilm(Ts)
  D_AB(Ts)
  Sc(Ts)
  Sh(Ts)
  hm(Ts)
  Re_chord
  nu
  ];
%% Result Units
transferUnits = {
  'Dimensionless'
  'Dimensionless'
  'W/m²·K'
  'Dimensionless'
  '°C'
  'K'
  'm²/s'
  'Dimensionless'
  'Dimensionless'
  'm/s'
  'Dimensionless'
  'm²/s'
  };
%% Individual Equation Parameters
% Each card displays the variables used in its equation
inputSymbols = {
  {'\rho_a','V','D_{LE}','\mu_a'}
  {'Coefficient','Re_D','Exponent'}
  {'Nu_0','k_a','D_{LE}'}
  {'Pr','Exponent'}
  {'T_\infty','r_f','V','c_{p,a}'}
  {'T_s','T_\infty','Conversion'}
  {'D_{ref}','T_{film}','T_{ref}','P_{ref}','P_\infty'}
  {'\nu','D_{AB}'}
  {'Nu_0','Sc','Pr'}
  {'Sh','D_{AB}','D_{LE}'}
  {'\rho_a','V','c','\mu_a'}
  {'\mu_a','\rho_a'}
  };
%% Calculated Values of Individual Parameters
inputValues = {
  [rhoAir V D_LE muAir]
  [1.10 Re 0.472]
  [Nu kAir D_LE]
  [PrAir 1/3]
  [Tinf recoveryFactor V cpAir]
  [Ts Tinf 273.15]
  [Dref Tfilm(Ts) Tref Pref Pinf]
  [nu D_AB(Ts)]
  [Nu Sc(Ts) PrAir]
  [Sh(Ts) D_AB(Ts) D_LE]
  [rhoAir V c muAir]
  [muAir rhoAir]
  };
%% Individual Parameter Units
inputUnits = {
  {'kg/m³','m/s','m','Pa·s'}
  {'–','–','–'}
  {'–','W/m·K','m'}
  {'–','–'}
  {'°C','–','m/s','J/kg·K'}
  {'°C','°C','K offset'}
  {'m²/s','K','K','Pa','Pa'}
  {'m²/s','m²/s'}
  {'–','–','–'}
  {'–','m²/s','m'}
  {'kg/m³','m/s','m','Pa·s'}
  {'Pa·s','kg/m³'}
  };
%% Physical Meaning of Each Result
descriptions = {
  'Ratio of inertial to viscous forces at the leading edge.'
  'Poinsatte correlation for NACA 0012 at zero angle of attack.'
  'Determines the convective heat flux in the energy balance.'
  'Approximate recovery of kinetic energy into thermal energy.'
  'Air temperature corrected for aerodynamic heating.'
  'Mean temperature between the ice surface and ambient air.'
  'Diffusion of water vapor through the surrounding air.'
  'Ratio of momentum diffusivity to mass diffusivity.'
  'Dimensionless convective mass transfer coefficient.'
  'Determines the sublimation or deposition mass flux.'
  'Used to check the experimental applicability of the correlation.'
  'Ratio of dynamic viscosity to air density.'
  };
%% Positions of Equation Cards
cardRows = [2 4 6 8 8 10 12 14 16 18 20 20];
cardColumns = {
  [1 2]
  [1 2]
  [1 2]
  1
  2
  [1 2]
  [1 2]
  [1 2]
  [1 2]
  [1 2]
  1
  2
  };
%% Construct the Visual Equation Cards
for i = 1:length(transferNames)
  % White equation card
  panel = uipanel(tr,...
      'BackgroundColor',cardWhite,...
      'BorderType','line',...
      'HighlightColor',[0.84 0.90 0.94]);
  panel.Layout.Row = cardRows(i);
  panel.Layout.Column = cardColumns{i};
  % Number of parameters in this equation
  n = length(inputValues{i});
  % Internal layout of each equation card
  g = uigridlayout(panel,[5 n]);
  g.BackgroundColor = cardWhite;
  g.RowHeight = {25,25,55,35,18};
  g.ColumnWidth = repmat({'1x'},1,n);
  g.Padding = [12 8 12 8];
  g.RowSpacing = 4;
  g.ColumnSpacing = 8;
  %% Card Heading and Equation Number
  heading = uilabel(g,...
      'Text',sprintf('%s  |  Eq. (%02d)',...
      transferNames{i},i),...
      'FontName','Arial',...
      'FontSize',13,...
      'FontWeight','bold',...
      'FontColor',navy);
  heading.Layout.Row = 1;
  heading.Layout.Column = [1 n];
  %% Governing Equation in Smaller Font
  equation = uilabel(g,...
      'Text',transferEq{i},...
      'Interpreter','tex',...
      'FontSize',14,...
      'FontColor',navy,...
      'HorizontalAlignment','center');
  equation.Layout.Row = 2;
  equation.Layout.Column = [1 n];
  %% Small Parameter Cards
  for j = 1:n
      inputPanel = uipanel(g,...
          'BackgroundColor',paleBlue,...
          'BorderType','none');
      inputPanel.Layout.Row = 3;
      inputPanel.Layout.Column = j;
      inputGrid = uigridlayout(inputPanel,[3 1]);
      inputGrid.BackgroundColor = paleBlue;
      inputGrid.RowHeight = {14,18,13};
      inputGrid.Padding = [2 2 2 2];
      inputGrid.RowSpacing = 0;
      % Symbol
      uilabel(inputGrid,...
          'Text',inputSymbols{i}{j},...
          'Interpreter','tex',...
          'FontSize',11,...
          'FontColor',mutedBlue,...
          'HorizontalAlignment','center');
      % Numerical value
      parameterValue = inputValues{i}(j);
      if isfinite(parameterValue)
          valueText = sprintf('%.5g',parameterValue);
      else
          valueText = 'N/A';
      end
      uilabel(inputGrid,...
          'Text',valueText,...
          'FontName','Arial',...
          'FontSize',14,...
          'FontWeight','bold',...
          'FontColor',blue,...
          'HorizontalAlignment','center');
      % Unit
      uilabel(inputGrid,...
          'Text',inputUnits{i}{j},...
          'FontName','Arial',...
          'FontSize',9,...
          'FontColor',mutedBlue,...
          'HorizontalAlignment','center');
  end
  %% Main Calculated Result
  if isfinite(transferResults(i))
      if strcmp(transferUnits{i},'Dimensionless')
          resultText = sprintf('%.5g',...
              transferResults(i));
      else
          resultText = sprintf('%.5g  %s',...
              transferResults(i),...
              transferUnits{i});
      end
  else
      resultText = 'N/A';
  end
  result = uilabel(g,...
      'Text',resultText,...
      'FontName','Arial',...
      'FontSize',26,...
      'FontWeight','bold',...
      'FontColor',blue,...
      'HorizontalAlignment','center');
  result.Layout.Row = 4;
  result.Layout.Column = [1 n];
  %% Physical Meaning
  description = uilabel(g,...
      'Text',descriptions{i},...
      'FontName','Arial',...
      'FontSize',10,...
      'FontColor',mutedBlue,...
      'HorizontalAlignment','center');
  description.Layout.Row = 5;
  description.Layout.Column = [1 n];
end
%% Dashboard Footer
footer = uilabel(tr,...
  'Text',['ICE LAB | Poinsatte correlation | ' ...
  'Heat and mass transfer analogy'],...
  'FontSize',11,...
  'FontColor',mutedBlue,...
  'HorizontalAlignment','center');
footer.Layout.Row = 21;
footer.Layout.Column = [1 2];
%% H.4 Mass Conservation Dashboard
% Scrollable layout with sufficient space for every card
mg = uigridlayout(massTab,[9 1]);
mg.BackgroundColor = light;
mg.Scrollable = 'on';
mg.RowHeight = {50,220,25,220,25,220,25,220,80};
mg.Padding = [18 14 18 14];
mg.RowSpacing = 8;
% Main heading
heading = uilabel(mg,...
  'Text','MASS CONSERVATION | Calculation Pathway',...
  'FontSize',21,...
  'FontWeight','bold',...
  'FontColor',navy);
heading.Layout.Row = 1;
heading.Layout.Column = 1;
%% Collection Efficiency
massEquationCard(mg,2,...
  '01 | Collection Efficiency',...
  '\beta_0 = B/(1+B),   B = 1.4(K_0-0.125)^{0.84}',...
  {'Re_d','K','K_0'},...
  [Re_d K K0],...
  {'Dimensionless','Dimensionless','Dimensionless'},...
  beta,...
  'Dimensionless',...
  'Fraction of incoming droplets collected at the stagnation point.',...
  blue);
%% Directional Arrow
a = uilabel(mg,...
  'Text','↓',...
  'FontSize',23,...
  'FontWeight','bold',...
  'FontColor',blue,...
  'HorizontalAlignment','center');
a.Layout.Row = 3;
a.Layout.Column = 1;
%% Impinging Water Mass Flux
massEquationCard(mg,4,...
  '02 | Impinging Water Mass Flux',...
  'm''''_{imp} = \beta_0 \times LWC \times V',...
  {'\beta_0','LWC','V'},...
  [beta LWC V],...
  {'Dimensionless','kg/m³','m/s'},...
  m_imp,...
  'kg/m²·s',...
  'Mass of liquid water reaching the surface per unit area and time.',...
  blue);
%% Directional Arrow
a = uilabel(mg,...
  'Text','↓',...
  'FontSize',23,...
  'FontColor',blue,...
  'HorizontalAlignment','center');
a.Layout.Row = 5;
a.Layout.Column = 1;
%% Sublimation / Deposition
massEquationCard(mg,6,...
  '03 | Sublimation / Deposition',...
  'm''''_{sub} = h_m(\rho_{v,s}-\rho_{v,\infty})',...
  {'h_m','\rho_{v,s}','\rho_{v,\infty}'},...
  [hm(Ts) rho_v_s(Ts) rho_v_inf],...
  {'m/s','kg/m³','kg/m³'},...
  sublimationFlux,...
  'kg/m²·s',...
  'Positive values indicate sublimation; negative values indicate deposition.',...
  blue);
%% Directional Arrow
a = uilabel(mg,...
  'Text','↓',...
  'FontSize',23,...
  'FontColor',blue,...
  'HorizontalAlignment','center');
a.Layout.Row = 7;
a.Layout.Column = 1;
%% Net Ice Accumulation
massEquationCard(mg,8,...
  '04 | Net Ice Accumulation',...
  'm''''_{ice} = m''''_{imp} - m''''_{sub}',...
  {'m''''_{imp}','m''''_{sub}'},...
  [m_imp sublimationFlux],...
  {'kg/m²·s','kg/m²·s'},...
  m_ice,...
  'kg/m²·s',...
  'Net ice mass flux used in the time-dependent growth calculation.',...
  blue);
%% Mass Conservation Verification
massCheck = uipanel(mg,...
  'BackgroundColor',white,...
  'BorderType','none');
massCheck.Layout.Row = 9;
massCheck.Layout.Column = 1;
mc = uigridlayout(massCheck,[2 1]);
mc.RowHeight = {24,30};
mc.Padding = [8 5 8 5];
mc.RowSpacing = 4;
mc.BackgroundColor = white;
uilabel(mc,...
  'Text','MASS BALANCE RESIDUAL',...
  'FontSize',12,...
  'FontWeight','bold',...
  'HorizontalAlignment','center',...
  'FontColor',navy);
if validSolution
  massStatusColor = green;
else
  massStatusColor = red;
end
uilabel(mc,...
  'Text',formatValue(massResidual,'kg/m²·s'),...
  'FontSize',20,...
  'FontWeight','bold',...
  'HorizontalAlignment','center',...
  'FontColor',massStatusColor);
%% H.5 Energy Conservation Dashboard
eng = uigridlayout(energyTab,[5 2]);
eng.BackgroundColor = light;
eng.Scrollable = 'on';
% Explicit row heights prevent clipping
eng.RowHeight = {45,120,75,355,310};
eng.ColumnWidth = {'1x','1x'};
eng.RowSpacing = 12;
eng.ColumnSpacing = 12;
eng.Padding = [15 12 15 12];
%% Energy Balance Heading
heading = uilabel(eng,...
  'Text','ENERGY CONSERVATION | Surface Heat Balance',...
  'FontSize',21,...
  'FontWeight','bold',...
  'FontColor',navy);
heading.Layout.Row = 1;
heading.Layout.Column = [1 2];
%% Calculate Individual Heat Fluxes
q = [
  q_freeze
  q_KE
  q_aero
  q_ice_sens(Tplot)
  q_conv(Tplot)
  q_imp
  q_sub(Tplot)
  ];
totalGain = sum(q(1:4));
totalLoss = sum(q(5:7));
%% Summary Cards
summaryCard(eng,2,1,...
  'TOTAL HEAT GAIN TERMS',...
  '\Sigma q''''_{gain}',...
  totalGain,...
  'W/m²',...
  red);
summaryCard(eng,2,2,...
  'TOTAL HEAT LOSS TERMS',...
  '\Sigma q''''_{loss}',...
  totalLoss,...
  'W/m²',...
  blue);
%% Energy Conservation Verification
ep = uipanel(eng,...
  'BackgroundColor',white,...
  'BorderType','none');
ep.Layout.Row = 3;
ep.Layout.Column = [1 2];
eg = uigridlayout(ep,[2 1]);
eg.RowHeight = {24,30};
eg.RowSpacing = 4;
eg.Padding = [8 5 8 5];
eg.BackgroundColor = white;
uilabel(eg,...
  'Text','ENERGY BALANCE | Qgain - Qloss',...
  'FontSize',13,...
  'FontWeight','bold',...
  'FontColor',navy,...
  'HorizontalAlignment','center');
if validSolution
  residualText = sprintf('Residual = %.4g W/m²',...
      energyResidual);
  residualColor = green;
else
  residualText = sprintf(...
      'No rime solution | Trial residual at 0°C = %.4g W/m²',...
      energyBalance(Tplot));
  residualColor = red;
end
uilabel(eg,...
  'Text',residualText,...
  'FontSize',19,...
  'FontWeight','bold',...
  'FontColor',residualColor,...
  'HorizontalAlignment','center');
%% Individual Heat Transfer Mechanisms
names = {
  'Latent heat of freezing'
  'Droplet kinetic energy'
  'Aerodynamic heating'
  'Ice sensible heat'
  'Forced convection'
  'Water sensible heat'
  'Sublimation heat transfer'
  };
eqs = {
  'q''''_{freeze} = m''''_{imp} L_f'
  'q''''_{KE} = 0.5 m''''_{imp} V^2'
  'q''''_{aero} = h_c(T_{rec}-T_\infty)'
  'q''''_{ice,sens} = m''''_{imp} c_{p,i}(T_f-T_s)'
  'q''''_{conv} = h_c(T_s-T_\infty)'
  'q''''_{imp} = m''''_{imp} c_{p,w}(T_f-T_\infty)'
  'q''''_{sub} = m''''_{sub} L_{sub}'
  };
%% Parameters Used in Each Equation
energySymbols = {
  {'m''''_{imp}','L_f'}
  {'m''''_{imp}','V'}
  {'h_c','T_{rec}','T_\infty'}
  {'m''''_{imp}','c_{p,i}','T_f','T_s'}
  {'h_c','T_s','T_\infty'}
  {'m''''_{imp}','c_{p,w}','T_f','T_\infty'}
  {'m''''_{sub}','L_{sub}'}
  };
energyValues = {
  [m_imp latentHeat]
  [m_imp V]
  [hc Trec Tinf]
  [m_imp cpIce Tf Tplot]
  [hc Tplot Tinf]
  [m_imp cpWater Tf Tinf]
  [q(7)/latentSub latentSub]
  };
energyUnits = {
  {'kg/m²·s','J/kg'}
  {'kg/m²·s','m/s'}
  {'W/m²·K','°C','°C'}
  {'kg/m²·s','J/kg·K','°C','°C'}
  {'W/m²·K','°C','°C'}
  {'kg/m²·s','J/kg·K','°C','°C'}
  {'kg/m²·s','J/kg'}
  };
why = {
  'Latent heat released when the collected water freezes.'
  'Kinetic energy dissipated by the impacting droplets.'
  'Aerodynamic recovery heating, separated from convection.'
  'Sensible heat released as newly formed ice cools.'
  'Heat exchanged between the surface and ambient airflow.'
  'Energy required to heat supercooled water to freezing.'
  'Positive: sublimation. Negative: vapor deposition.'
  };
%% Left Side - Clickable Heat Flux Cards
buttonPanel = uipanel(eng,...
  'BackgroundColor',white,...
  'BorderType','none');
buttonPanel.Layout.Row = 4;
buttonPanel.Layout.Column = 1;
buttons = uigridlayout(buttonPanel,[8 1]);
% 28 + 7*35 + 7*6 + 16 = 331 pixels
% Fits within the 355-pixel parent row
buttons.RowHeight = {28,35,35,35,35,35,35,35};
buttons.RowSpacing = 6;
buttons.Padding = [8 8 8 8];
buttons.BackgroundColor = white;
buttonHeading = uilabel(buttons,...
  'Text','INDIVIDUAL HEAT FLUXES',...
  'FontSize',14,...
  'FontWeight','bold',...
  'FontColor',navy);
buttonHeading.Layout.Row = 1;
buttonHeading.Layout.Column = 1;
for i = 1:7
  if i <= 4
      col = red;
      bg = [1.00 0.95 0.92];
  else
      col = blue;
      bg = [0.92 0.96 1.00];
  end
  b = uibutton(buttons,...
      'Text',sprintf('%s  |  %.3f W/m²   >',...
      names{i},q(i)),...
      'FontSize',13,...
      'FontWeight','bold',...
      'FontColor',col,...
      'BackgroundColor',bg,...
      'ButtonPushedFcn',@(~,~)showTerm(i));
  b.Layout.Row = i+1;
  b.Layout.Column = 1;
end
%% Right Side - Selected Equation and Numerical Inputs
detailPanel = uipanel(eng,...
  'BackgroundColor',white,...
  'BorderType','none');
detailPanel.Layout.Row = 4;
detailPanel.Layout.Column = 2;
detail = uigridlayout(detailPanel,[6 1]);
detail.RowHeight = {30,38,115,40,45,25};
detail.RowSpacing = 5;
detail.Padding = [12 8 12 8];
detail.BackgroundColor = white;
% Selected heat transfer mechanism
detailTitle = uilabel(detail,...
  'FontSize',19,...
  'FontWeight','bold',...
  'FontColor',navy);
detailTitle.Layout.Row = 1;
detailTitle.Layout.Column = 1;
% Governing equation
detailEq = uilabel(detail,...
  'Interpreter','tex',...
  'FontSize',16,...
  'HorizontalAlignment','center',...
  'FontColor',navy);
detailEq.Layout.Row = 2;
detailEq.Layout.Column = 1;
% Small parameter cards
detailInputs = uigridlayout(detail,[1 4]);
detailInputs.Layout.Row = 3;
detailInputs.Layout.Column = 1;
detailInputs.RowHeight = {'1x'};
detailInputs.ColumnWidth = {'1x','1x','1x','1x'};
detailInputs.Padding = [2 2 2 2];
detailInputs.ColumnSpacing = 7;
detailInputs.BackgroundColor = white;
% Main heat flux result
detailResult = uilabel(detail,...
  'FontSize',25,...
  'FontWeight','bold',...
  'HorizontalAlignment','center');
detailResult.Layout.Row = 4;
detailResult.Layout.Column = 1;
% Physical explanation
detailWhy = uilabel(detail,...
  'FontSize',12,...
  'WordWrap','on',...
  'FontColor',muted,...
  'HorizontalAlignment','center');
detailWhy.Layout.Row = 5;
detailWhy.Layout.Column = 1;
% Heat gain or loss classification
detailType = uilabel(detail,...
  'FontSize',12,...
  'HorizontalAlignment','center',...
  'FontColor',muted);
detailType.Layout.Row = 6;
detailType.Layout.Column = 1;
% Display first energy term
showTerm(1);
%% Heat Transfer Contributions Graph
axQ = uiaxes(eng);
axQ.Layout.Row = 5;
axQ.Layout.Column = 1;
axQ.BackgroundColor = white;
axQ.FontName = 'Arial';
axQ.FontSize = 11;
bb = bar(axQ,q,...
  'FaceColor','flat',...
  'EdgeColor','none',...
  'BarWidth',0.65);
bb.CData = [
  repmat([0.85 0.43 0.28],4,1)
  repmat([0.25 0.60 0.80],3,1)
  ];
axQ.XTick = 1:7;
axQ.XTickLabel = {
  'Freezing'
  'Kinetic'
  'Aero'
  'Ice'
  'Convection'
  'Water'
  'Sublimation'
  };
xtickangle(axQ,25);
ylabel(axQ,'Signed heat flux (W/m²)');
if validSolution
  title(axQ,'Heat Transfer Contributions');
else
  title(axQ,'Trial Heat Fluxes at 0°C');
end
grid(axQ,'on');
axQ.GridAlpha = 0.12;
hold(axQ,'on');
% Provide enough space for positive and negative labels
qScale = max(1,max(abs(q)));
lowerLimit = min(0,min(q))-0.15*qScale;
upperLimit = max(0,max(q))+0.20*qScale;
ylim(axQ,[lowerLimit upperLimit]);
% Display numerical value on every bar
for i = 1:7
  if q(i) >= 0
      labelY = q(i)+0.025*qScale;
      alignment = 'bottom';
  else
      labelY = q(i)-0.025*qScale;
      alignment = 'top';
  end
  text(axQ,i,labelY,...
      sprintf('%.1f',q(i)),...
      'FontSize',10,...
      'FontWeight','bold',...
      'HorizontalAlignment','center',...
      'VerticalAlignment',alignment,...
      'Color',navy);
end
yline(axQ,0,'Color',[0.5 0.5 0.5]);
%% Numerical Energy Balance Solution
axF = uiaxes(eng);
axF.Layout.Row = 5;
axF.Layout.Column = 2;
axF.BackgroundColor = white;
axF.FontName = 'Arial';
axF.FontSize = 11;
trial = -60:0.5:0;
residualValues = arrayfun(energyBalance,trial);
plot(axF,trial,residualValues,...
  'Color',blue,...
  'LineWidth',2.5);
hold(axF,'on');
yline(axF,0,'--',...
  'Color',[0.4 0.4 0.4],...
  'LineWidth',1.2);
if validSolution
  plot(axF,Ts,energyResidual,'o',...
      'MarkerFaceColor',green,...
      'MarkerEdgeColor','white',...
      'MarkerSize',10);
  xline(axF,Ts,'--',...
      'Color',green,...
      'LineWidth',1.2);
  text(axF,Ts,0,...
      sprintf('  T_s = %.2f°C',Ts),...
      'FontSize',11,...
      'FontWeight','bold',...
      'Color',green,...
      'HorizontalAlignment','right',...
      'VerticalAlignment','bottom');
  title(axF,'Numerical Surface Temperature Solution');
else
  title(axF,'No Admissible Rime Solution');
end
xlabel(axF,'Surface temperature (°C)');
ylabel(axF,'Energy residual (W/m²)');
grid(axF,'on');
axF.GridAlpha = 0.12;
xlim(axF,[-60 0]);
%% H.6 Complete Numerical Results Table
rt = uigridlayout(resultsTab,[3 1]);
rt.BackgroundColor = light;
rt.RowHeight = {50,35,'1x'};
rt.Padding = [15 12 15 12];
rt.RowSpacing = 8;
% Results heading
heading = uilabel(rt,...
  'Text','COMPLETE ENGINEERING RESULTS',...
  'FontSize',22,...
  'FontWeight','bold',...
  'FontColor',navy);
heading.Layout.Row = 1;
heading.Layout.Column = 1;
% Operating conditions
conditionLabel = uilabel(rt,...
  'Text',sprintf(...
  'V = %.1f m/s   |   LWC = %.2f g/m³   |   T = %.1f°C   |   %s',...
  V,LWC*1000,Tinf,icingCondition),...
  'FontSize',13,...
  'FontColor',blue,...
  'WordWrap','on');
conditionLabel.Layout.Row = 2;
conditionLabel.Layout.Column = 1;
%% Parameter Names
namesTable = {
  'Airspeed'
  'Liquid water content'
  'Ambient temperature'
  'Chord length'
  'Leading-edge diameter'
  'Air density'
  'Dynamic viscosity'
  'Air thermal conductivity'
  'Prandtl number'
  'Chord Reynolds number'
  'Leading-edge Reynolds number'
  'Nusselt number'
  'Convection coefficient'
  'Kinematic viscosity'
  'Recovery factor'
  'Recovery temperature'
  'Droplet Reynolds number'
  'Droplet inertia parameter'
  'Modified inertia parameter'
  'Collection efficiency'
  'Film temperature'
  'Mass diffusivity'
  'Schmidt number'
  'Sherwood number'
  'Lewis number'
  'Mass transfer coefficient'
  'Surface vapor density'
  'Ambient vapor density'
  'Surface temperature'
  'Impinging water mass flux'
  'Sublimation mass flux'
  'Net ice mass flux'
  'Freezing fraction'
  'Mass balance residual'
  'Energy balance residual'
  'Latent heat of freezing'
  'Droplet kinetic energy'
  'Aerodynamic heating'
  'Ice sensible heat'
  'Forced convection'
  'Water sensible heat'
  'Sublimation heat transfer'
  'Total heat gain terms'
  'Total heat loss terms'
  'Ice growth rate'
  sprintf('Ice thickness at %g s',duration)
  };
%% Parameter Symbols
symbolsTable = {
  'V'
  'LWC'
  'T∞'
  'c'
  'D_LE'
  'ρₐ'
  'μₐ'
  'kₐ'
  'Pr'
  'Re_c'
  'Re_D'
  'Nu₀'
  'h_c'
  'ν'
  'r_f'
  'T_rec'
  'Re_d'
  'K'
  'K₀'
  'β₀'
  'T_film'
  'D_AB'
  'Sc'
  'Sh'
  'Le'
  'h_m'
  'ρ_v,s'
  'ρ_v,∞'
  'T_s'
  'm_imp'
  'm_sub'
  'm_ice'
  'f'
  'R_mass'
  'R_energy'
  'q_freeze'
  'q_KE'
  'q_aero'
  'q_ice,sens'
  'q_conv'
  'q_imp'
  'q_sub'
  'Q_gain'
  'Q_loss'
  'dδ/dt'
  sprintf('δ(%g)',duration)
  };
%% Numerical Values
values = [
  V
  LWC*1000
  Tinf
  c
  D_LE
  rhoAir
  muAir
  kAir
  PrAir
  Re_chord
  Re
  Nu
  hc
  nu
  recoveryFactor
  Trec
  Re_d
  K
  K0
  beta
  Tfilm(Ts)
  D_AB(Ts)
  Sc(Ts)
  Sh(Ts)
  Le(Ts)
  hm(Ts)
  rho_v_s(Ts)
  rho_v_inf
  Ts
  m_imp
  sublimationFlux
  m_ice
  freezingFraction
  massResidual
  energyResidual
  iceValue(validSolution,q(1))
  iceValue(validSolution,q(2))
  iceValue(validSolution,q(3))
  iceValue(validSolution,q(4))
  iceValue(validSolution,q(5))
  iceValue(validSolution,q(6))
  iceValue(validSolution,q(7))
  iceValue(validSolution,totalGain)
  iceValue(validSolution,totalLoss)
  iceValue(growing,growthRate*1000)
  iceValue(growing,growthRate*1000*duration)
  ];
%% Corresponding Units
unitsTable = {
  'm/s'
  'g/m³'
  '°C'
  'm'
  'm'
  'kg/m³'
  'Pa·s'
  'W/m·K'
  '-'
  '-'
  '-'
  '-'
  'W/m²·K'
  'm²/s'
  '-'
  '°C'
  '-'
  '-'
  '-'
  '-'
  'K'
  'm²/s'
  '-'
  '-'
  '-'
  'm/s'
  'kg/m³'
  'kg/m³'
  '°C'
  'kg/m²·s'
  'kg/m²·s'
  'kg/m²·s'
  '-'
  'kg/m²·s'
  'W/m²'
  'W/m²'
  'W/m²'
  'W/m²'
  'W/m²'
  'W/m²'
  'W/m²'
  'W/m²'
  'W/m²'
  'W/m²'
  'mm/s'
  'mm'
  };
%% Construct and Display Results Table
% Convert results to readable strings
formattedValues = cell(size(values));
for i = 1:numel(values)
  if isfinite(values(i))
      formattedValues{i} = sprintf('%.7g',values(i));
  else
      formattedValues{i} = 'N/A';
  end
end
% Combine into one cell array for reliable UI display
tableData = [
  namesTable,...
  symbolsTable,...
  formattedValues,...
  unitsTable
  ];
ut = uitable(rt,...
  'Data',tableData,...
  'ColumnName',{'Parameter','Symbol','Calculated Value','Unit'},...
  'RowName',[],...
  'FontSize',13,...
  'ColumnEditable',[false false false false]);
% Explicit placement of results table
ut.Layout.Row = 3;
ut.Layout.Column = 1;
ut.ColumnWidth = {290,110,180,130};
ut.BackgroundColor = [
  1 1 1
  0.94 0.97 0.99
  ];


%% H.7 NASA Experimental Validation Dashboard

% NASA experimental inputs are independently solved
% using our original computational model.

B = nasaCase;

white = [1 1 1];
grey = [0.58 0.64 0.69];
orange = [0.74 0.45 0.19];
muted = [0.35 0.47 0.57];
paleBlue = [0.92 0.96 0.99];


%% H.7.1 Validation Navigation

% Full-size container to prevent the nested tabs
% from appearing in the bottom-left corner.

validationRoot = uigridlayout(validationTab,[1 1]);

validationRoot.RowHeight = {'1x'};
validationRoot.ColumnWidth = {'1x'};
validationRoot.Padding = [0 0 0 0];
validationRoot.RowSpacing = 0;
validationRoot.ColumnSpacing = 0;
validationRoot.BackgroundColor = light;

validationTabs = uitabgroup(validationRoot);

validationTabs.Layout.Row = 1;
validationTabs.Layout.Column = 1;

comparisonTab = uitab(validationTabs,...
    'Title','Model Validation');

thicknessTab = uitab(validationTabs,...
    'Title','Ice Thickness');

diagnosticsTab = uitab(validationTabs,...
    'Title','Thermal Diagnostics');


%% H.7.2 Main Validation Layout

vg = uigridlayout(comparisonTab,[11 1]);

vg.Scrollable = 'on';
vg.BackgroundColor = light;

vg.ColumnWidth = {'1x'};

vg.RowHeight = {...
    85,...       % Heading
    32,...       % Methodology heading
    130,...      % Methodology diagram
    32,...       % Inputs heading
    250,...      % Experimental inputs
    32,...       % Computational model heading
    215,...      % Equations and calculations
    65,...       % Reynolds number check
    32,...       % Comparison heading
    215,...      % Validation table
    190};        % Assessment

vg.Padding = [18 14 18 14];
vg.RowSpacing = 10;


%% H.7.3 Main Heading

header = uipanel(vg,...
    'BackgroundColor',navy,...
    'BorderType','none');

header.Layout.Row = 1;

hg = uigridlayout(header,[2 1]);

hg.RowHeight = {35,25};
hg.Padding = [14 6 14 6];
hg.BackgroundColor = navy;

uilabel(hg,...
    'Text','NASA EXPERIMENTAL VALIDATION',...
    'FontSize',25,...
    'FontWeight','bold',...
    'FontColor','white');

uilabel(hg,...
    'Text',['Anderson & Tsao (2005) | NACA 0012 | ' ...
    '21 March 2001 | Run 4'],...
    'FontSize',13,...
    'FontColor',[0.75 0.88 0.97]);


%% H.7.4 Validation Methodology

heading = uilabel(vg,...
    'Text','01 | VALIDATION METHODOLOGY',...
    'FontSize',19,...
    'FontWeight','bold',...
    'FontColor',navy);

heading.Layout.Row = 2;


method = uigridlayout(vg,[1 7]);

method.Layout.Row = 3;

method.ColumnWidth = {...
    '1x',25,'1x',25,'1x',25,'1x'};

method.Padding = [0 0 0 0];
method.ColumnSpacing = 5;
method.BackgroundColor = light;


methodTitles = {
    'NASA INPUTS'
    'OUR MODEL'
    'NUMERICAL RESULTS'
    'VALIDATION'
    };


methodDescriptions = {
    'Use published NASA experimental conditions.'

    ['Apply Poinsatte correlation, droplet ' ...
    'collection, mass and energy balances.']

    ['Calculate collection efficiency, freezing ' ...
    'diagnostics and ice accumulation.']

    ['Compare our independently calculated ' ...
    'results with NASA reference data.']
    };


for j = 1:4

    pm = uipanel(method,...
        'BackgroundColor',white,...
        'BorderType','none');

    pm.Layout.Row = 1;
    pm.Layout.Column = 2*j-1;

    gm = uigridlayout(pm,[2 1]);

    gm.RowHeight = {28,'1x'};
    gm.Padding = [8 6 8 6];
    gm.BackgroundColor = white;

    uilabel(gm,...
        'Text',methodTitles{j},...
        'FontSize',13,...
        'FontWeight','bold',...
        'FontColor',blue,...
        'HorizontalAlignment','center');

    uilabel(gm,...
        'Text',methodDescriptions{j},...
        'FontSize',12,...
        'FontColor',navy,...
        'WordWrap','on',...
        'HorizontalAlignment','center');

end


for j = 1:3

    arrow = uilabel(method,...
        'Text','→',...
        'FontSize',25,...
        'FontWeight','bold',...
        'FontColor',blue,...
        'HorizontalAlignment','center');

    arrow.Layout.Row = 1;
    arrow.Layout.Column = 2*j;

end



%% H.7.5 NASA Experimental Conditions

heading = uilabel(vg,...
    'Text','02 | NASA EXPERIMENTAL INPUTS',...
    'FontSize',19,...
    'FontWeight','bold',...
    'FontColor',navy);

heading.Layout.Row = 4;


%% Experimental Input Cards

% Arrange the eight experimental parameters
% into two rows of four cards.

nasaInputs = uigridlayout(vg,[2 4]);

nasaInputs.Layout.Row = 5;
nasaInputs.Layout.Column = 1;

nasaInputs.RowHeight = {'1x','1x'};

nasaInputs.ColumnWidth = {...
    '1x','1x','1x','1x'};

nasaInputs.Padding = [0 0 0 0];

nasaInputs.RowSpacing = 12;
nasaInputs.ColumnSpacing = 12;

nasaInputs.BackgroundColor = light;


%% Names of Experimental Inputs

inputNames = {

    'CHORD LENGTH'
    'AIRSPEED'
    'AMBIENT TEMPERATURE'
    'LIQUID WATER CONTENT'
    'DROPLET DIAMETER'
    'EXPOSURE DURATION'
    'AIRFOIL GEOMETRY'
    'ANGLE OF ATTACK'

    };


%% Experimental Input Values

inputValues = {

    sprintf('%.3f m',B.c)

    sprintf('%.1f m/s',B.V)

    sprintf('%.1f °C',B.T)

    sprintf('%.3f g/m³',B.LWC*1000)

    sprintf('%.0f µm',B.d*1e6)

    sprintf('%.0f s',B.t)

    'NACA 0012'

    '0°'

    };


%% Description Under Each Numerical Value

inputDescriptions = {

    'Leading edge to trailing edge'

    'Experimental freestream velocity'

    'Icing tunnel air temperature'

    'Liquid water mass per unit air volume'

    'Median volume diameter (MVD)'

    'Total experimental icing time'

    'Symmetric airfoil, 12% thickness'

    'Zero incidence experimental condition'

    };


%% Construct the Experimental Input Cards

for j = 1:8

    % Determine card position

    cardRow = ceil(j/4);

    cardCol = mod(j-1,4)+1;


    % Individual white card

    inputPanel = uipanel(nasaInputs,...
        'BackgroundColor',white,...
        'BorderType','none');

    inputPanel.Layout.Row = cardRow;

    inputPanel.Layout.Column = cardCol;


    % Internal card layout

    inputGrid = uigridlayout(inputPanel,[3 1]);

    inputGrid.RowHeight = {25,'1x',35};

    inputGrid.Padding = [10 8 10 8];

    inputGrid.RowSpacing = 3;

    inputGrid.BackgroundColor = white;


    % Parameter name

    uilabel(inputGrid,...
        'Text',inputNames{j},...
        'FontSize',12,...
        'FontWeight','bold',...
        'FontColor',muted,...
        'HorizontalAlignment','center');


    % Experimental numerical value

    uilabel(inputGrid,...
        'Text',inputValues{j},...
        'FontSize',27,...
        'FontWeight','bold',...
        'FontColor',blue,...
        'HorizontalAlignment','center');


    % Description

    uilabel(inputGrid,...
        'Text',inputDescriptions{j},...
        'FontSize',11,...
        'FontColor',muted,...
        'HorizontalAlignment','center',...
        'WordWrap','on');

end



%% H.7.6 Our Computational Model

heading = uilabel(vg,...
    'Text','03 | INDEPENDENT COMPUTATIONAL MODEL',...
    'FontSize',19,...
    'FontWeight','bold',...
    'FontColor',navy);

heading.Layout.Row = 6;


D_validation = 2*1.1019*0.12^2*B.c;



modelData = {

'Leading-edge diameter', ...
'D_LE = 2(1.1019)(0.12)^2 c', ...
sprintf('%.4f',D_validation*1000), ...
'mm';

'Chord Reynolds number', ...
'Re_c = rho_a V c / mu_a', ...
sprintf('%.6g',B.R.Re_chord), ...
'-';

'Leading-edge Reynolds number', ...
'Re_D = rho_a V D_LE / mu_a', ...
sprintf('%.6g',B.R.Re), ...
'-';

'Nusselt number - Poinsatte', ...
'Nu_D = 1.10 Re_D^0.472', ...
sprintf('%.4f',B.R.Nu), ...
'-';

'Convection coefficient', ...
'h_c = Nu_D k_a / D_LE', ...
sprintf('%.4f',B.R.hc), ...
'W/m²·K';

'Collection efficiency', ...
'beta_0 = B/(1+B)', ...
sprintf('%.5f',B.R.beta), ...
'-';

'Impinging water mass flux', ...
'm_imp = beta_0 LWC V', ...
sprintf('%.7f',B.R.m_imp), ...
'kg/m²·s'

};



modelTable = uitable(vg,...
    'Data',modelData,...
    'ColumnName',{'Calculated parameter',...
    'Governing equation','Numerical result','Unit'},...
    'RowName',[],...
    'FontSize',13,...
    'ColumnEditable',[false false false false]);

modelTable.Layout.Row = 7;

modelTable.ColumnWidth = {...
    260,330,180,130};

modelTable.BackgroundColor = [
    1 1 1
    0.94 0.97 0.99
    ];


%% H.7.7 Reynolds Number Applicability

if B.ReValid

    reText = sprintf([...
        'Re_c = %.4g  |  WITHIN POINSATTE RANGE  |  ' ...
        '1.20e6 <= Re_c <= 4.52e6  |  No extrapolation'],...
        B.R.Re_chord);

    reColor = green;

else

    reText = 'OUTSIDE POINSATTE REYNOLDS RANGE';
    reColor = red;

end


reLabel = uilabel(vg,...
    'Text',reText,...
    'FontSize',14,...
    'FontWeight','bold',...
    'FontColor',reColor,...
    'WordWrap','on');

reLabel.Layout.Row = 8;



%% H.7.8 NASA Experimental vs Numerical Results

heading = uilabel(vg,...
    'Text','04 | NASA EXPERIMENTAL VS OUR NUMERICAL RESULTS',...
    'FontSize',19,...
    'FontWeight','bold',...
    'FontColor',navy);

heading.Layout.Row = 9;


% Compare the experimentally observed icing
% regime with the independently predicted regime.

if B.rimeAccepted

    predictedRegime = 'Rime ice';

    regimeAgreement = 'Agreement';

else

    predictedRegime = 'Outside predicted rime';

    regimeAgreement = 'Disagreement';

end


%% Experimental Comparison Table

% Only experimentally obtained reference data
% are used for the validation comparison.
%
% Collection efficiency remains an intermediate
% calculated parameter, not an experimental
% validation parameter.

validationData = {

'Freezing fraction - diagnostic', ...
sprintf('%.5f',B.fMeasured), ...
sprintf('%.5f',B.fDiagnostic), ...
sprintf('%.3f%%',B.errorFreezingExperimental);

'Ice thickness - conditional estimate (mm)', ...
sprintf('%.3f',B.deltaRef*1000), ...
sprintf('%.3f',B.deltaConditional*1000), ...
sprintf('%.3f%%',B.errorThicknessConditional);

'Icing regime', ...
'Observed rime ice', ...
predictedRegime, ...
regimeAgreement

};


validationTable = uitable(vg,...
    'Data',validationData,...
    'ColumnName',{...
    'Parameter',...
    'NASA experiment',...
    'Our computational model',...
    'Difference'},...
    'RowName',[],...
    'FontSize',13,...
    'ColumnEditable',[false false false false]);


validationTable.Layout.Row = 10;

validationTable.ColumnWidth = {...
    350,180,225,130};


validationTable.BackgroundColor = [

1 1 1
0.94 0.97 0.99

];

%% H.7.9 Overall Experimental Validation Assessment

assessmentPanel = uipanel(vg,...
    'BackgroundColor',white,...
    'BorderType','none');

assessmentPanel.Layout.Row = 11;


ag = uigridlayout(assessmentPanel,[3 1]);

ag.RowHeight = {30,32,'1x'};
ag.Padding = [12 8 12 8];
ag.BackgroundColor = white;


uilabel(ag,...
    'Text','05 | EXPERIMENTAL VALIDATION ASSESSMENT',...
    'FontSize',19,...
    'FontWeight','bold',...
    'FontColor',navy);


%% Assessment of the Numerical Results

if B.rimeAccepted && isfinite(B.deltaFull)

    assessmentText = ...
        'FULL RIME SOLUTION AVAILABLE';

    assessmentColor = green;

    explanation = sprintf([...
        'NASA experimental conditions were independently ' ...
        'solved using our computational model. ' ...
        'The diagnostic freezing fraction differs from the ' ...
        'experimentally derived value by %.3f%%. ' ...
        'The full thermal-model ice thickness differs ' ...
        'from NASA measured thickness by %.3f%%. ' ...
        'No mathematical equations or empirical ' ...
        'correlations have been adjusted.'],...
        B.errorFreezingExperimental,...
        B.errorThicknessFull);

else

    assessmentText = ...
        'PARTIAL EXPERIMENTAL VALIDATION';

    assessmentColor = orange;

    explanation = sprintf([...
        'NASA experimental conditions were independently ' ...
        'solved using our original computational model. ' ...
        'The diagnostic freezing fraction differs from ' ...
        'NASA experimentally derived freezing fraction ' ...
        'by %.3f%%. The conditional ice thickness differs ' ...
        'from NASA measured thickness by %.3f%%. ' ...
        'However, the complete-freezing energy balance ' ...
        'does not produce an admissible rime solution. ' ...
        'The thickness agreement is therefore conditional. ' ...
        'No empirical correlations have been adjusted.'],...
        B.errorFreezingExperimental,...
        B.errorThicknessConditional);

end


uilabel(ag,...
    'Text',assessmentText,...
    'FontSize',16,...
    'FontWeight','bold',...
    'FontColor',assessmentColor);


uilabel(ag,...
    'Text',explanation,...
    'FontSize',13,...
    'FontColor',navy,...
    'WordWrap','on');
%% H.7.10 ICE THICKNESS VALIDATION SUBTAB


tg = uigridlayout(thicknessTab,[7 1]);

tg.Scrollable = 'on';
tg.BackgroundColor = light;

tg.ColumnWidth = {'1x'};

tg.RowHeight = {...
    80,...       % Main heading
    135,...      % Numerical result cards
    85,...       % Ice thickness equation
    420,...      % Ice growth history graph
    110,...      % Normalized ice thickness table
    110,...      % Validation limitations
    85};         % Reference

tg.Padding = [18 14 18 14];
tg.RowSpacing = 12;

%% Ice Thickness Heading

th = uipanel(tg,...
    'BackgroundColor',navy,...
    'BorderType','none');

th.Layout.Row = 1;

thg = uigridlayout(th,[2 1]);

thg.RowHeight = {35,25};
thg.Padding = [12 5 12 5];
thg.BackgroundColor = navy;

uilabel(thg,...
    'Text','ICE THICKNESS VALIDATION',...
    'FontSize',25,...
    'FontWeight','bold',...
    'FontColor','white');

uilabel(thg,...
    'Text',['NASA experimental thickness vs numerical ' ...
    'ice accumulation estimates'],...
    'FontSize',13,...
    'FontColor',[0.75 0.88 0.97]);


%% Ice Thickness Summary Cards

tc = uigridlayout(tg,[1 3]);

tc.Layout.Row = 2;

tc.ColumnWidth = {'1x','1x','1x'};
tc.Padding = [0 0 0 0];
tc.BackgroundColor = light;


summaryCard(tc,1,1,...
    'NASA MEASURED THICKNESS',...
    '\delta_{exp}',...
    B.deltaRef*1000,...
    'mm',...
    grey);


summaryCard(tc,1,2,...
    'CONDITIONAL NUMERICAL THICKNESS',...
    '\delta_{conditional}',...
    B.deltaConditional*1000,...
    'mm',...
    blue);


summaryCard(tc,1,3,...
    'THICKNESS DIFFERENCE',...
    '|\delta_{num}-\delta_{exp}|/\delta_{exp}',...
    B.errorThicknessConditional,...
    '%',...
    blue);

%% Thickness Calculation Explanation

formulaNote = uilabel(tg,...
    'Text',sprintf([...
        'Conditional thickness: delta = beta_0 x LWC x V x t / rho_ice\n' ...
        'delta = %.5f x %.6f x %.2f x %.0f / %.0f = %.3f mm'],...
        B.R.beta,B.LWC,B.V,B.t,rhoIce,...
        B.deltaConditional*1000),...
    'FontSize',14,...
    'FontColor',navy,...
    'WordWrap','on');

formulaNote.Layout.Row = 3;


%% Ice Growth History Comparison

historyPanel = uipanel(tg,...
    'BackgroundColor',white,...
    'BorderType','none');

historyPanel.Layout.Row = 4;

historyGrid = uigridlayout(historyPanel,[1 1]);

historyGrid.RowHeight = {'1x'};
historyGrid.ColumnWidth = {'1x'};
historyGrid.Padding = [12 10 12 10];

axGrowth = uiaxes(historyGrid);

axGrowth.FontSize = 13;
axGrowth.BackgroundColor = white;


validationTime = linspace(0,B.t,200);

conditionalGrowth = ...
    B.R.m_imp/rhoIce*validationTime*1000;


plot(axGrowth,...
    validationTime,...
    conditionalGrowth,...
    'Color',blue,...
    'LineWidth',2.5,...
    'DisplayName','Conditional numerical growth');

hold(axGrowth,'on');


% NASA provides the final experimental thickness.
% Do not assume intermediate experimental measurements.

plot(axGrowth,...
    B.t,...
    B.deltaRef*1000,...
    'o',...
    'MarkerSize',11,...
    'MarkerFaceColor',grey,...
    'MarkerEdgeColor',navy,...
    'LineWidth',1.5,...
    'DisplayName','NASA measured final thickness');


if isfinite(B.deltaFull)

    fullGrowth = ...
        B.R.m_ice/rhoIce*validationTime*1000;

    plot(axGrowth,...
        validationTime,...
        fullGrowth,...
        '--',...
        'Color',green,...
        'LineWidth',2,...
        'DisplayName','Full thermal-model growth');

end


xlabel(axGrowth,'Exposure time (s)');

ylabel(axGrowth,'Ice thickness (mm)');

title(axGrowth,...
    'Numerical Ice Growth and Experimental Final Measurement');

legend(axGrowth,'Location','northwest');

xlim(axGrowth,[0 B.t*1.05]);

grid(axGrowth,'on');


%% Normalized Ice Thickness Table

normalizedData = {

'NASA measured', ...
sprintf('%.6f',...
B.normalizedThicknessReference);

'Conditional numerical', ...
sprintf('%.6f',...
B.normalizedThicknessConditional)

};

normalizedTable = uitable(tg,...
    'Data',normalizedData,...
    'ColumnName',{'Source',...
    'Normalized ice thickness (delta/c)'},...
    'RowName',[],...
    'FontSize',13);

normalizedTable.Layout.Row = 5;

normalizedTable.ColumnWidth = {...
    350,350};


%% Thickness Validation Limitation

if isfinite(B.deltaFull)

    thicknessExplanation = sprintf([...
        'The full thermal model predicts an ice thickness ' ...
        'of %.3f mm, compared with NASA''s measured %.3f mm. ' ...
        'The corresponding discrepancy is %.3f%%.'],...
        B.deltaFull*1000,...
        B.deltaRef*1000,...
        B.errorThicknessFull);

else

    thicknessExplanation = [...
        'The conditional thickness assumes that all impinging ' ...
        'water freezes and that sublimation is neglected. ' ...
        'The full thermal model does not predict complete freezing ' ...
        'for this experiment. Therefore, the conditional thickness ' ...
        'comparison represents a mass-only assessment, not full ' ...
        'coupled thermal-model validation.'];

end


limitationLabel = uilabel(tg,...
    'Text',thicknessExplanation,...
    'FontSize',13,...
    'FontColor',orange,...
    'FontWeight','bold',...
    'WordWrap','on');

limitationLabel.Layout.Row = 6;


sourceLabel = uilabel(tg,...
    'Text',['Source: Anderson and Tsao (2005), ' ...
    'Evaluation and Validation of the Messinger Freezing Fraction, ' ...
    'NASA/CR-2005-213852, Table I and Figure 2(c).'],...
    'FontSize',11,...
    'FontColor',muted,...
    'WordWrap','on');

sourceLabel.Layout.Row = 7;


%% H.7.11 THERMAL DIAGNOSTICS SUBTAB


dg = uigridlayout(diagnosticsTab,[9 1]);

dg.Scrollable = 'on';
dg.BackgroundColor = light;

dg.ColumnWidth = {'1x'};

dg.RowHeight = {...
    80,...       % Main heading
    135,...      % Heat gain, loss and residual cards
    1050,...     % Detailed heat transfer calculations
    340,...      % Thermal contributions graph
    340,...      % Experimental freezing comparison
    100,...      % Diagnostic freezing calculation
    340,...      % Energy balance residual
    130,...      % Sensitivity summary
    100};        % Final explanation

dg.Padding = [18 14 18 14];
dg.RowSpacing = 12;


%% Thermal Diagnostics Heading

dHeader = uipanel(dg,...
    'BackgroundColor',navy,...
    'BorderType','none');

dHeader.Layout.Row = 1;

dh = uigridlayout(dHeader,[2 1]);

dh.RowHeight = {35,25};
dh.Padding = [12 5 12 5];
dh.BackgroundColor = navy;

uilabel(dh,...
    'Text','THERMAL DIAGNOSTICS',...
    'FontSize',25,...
    'FontWeight','bold',...
    'FontColor','white');

uilabel(dh,...
    'Text',['Investigation of the freezing fraction ' ...
    'and complete-freezing criterion'],...
    'FontSize',13,...
    'FontColor',[0.75 0.88 0.97]);


%% Thermal Summary Cards

dc = uigridlayout(dg,[1 3]);

dc.Layout.Row = 2;

dc.ColumnWidth = {'1x','1x','1x'};
dc.Padding = [0 0 0 0];
dc.BackgroundColor = light;


summaryCard(dc,1,1,...
    'TOTAL HEAT GAINS',...
    '\Sigma q''''_{gain}',...
    B.gain,...
    'W/m²',...
    red);


summaryCard(dc,1,2,...
    'TOTAL HEAT LOSSES',...
    '\Sigma q''''_{loss}',...
    B.loss,...
    'W/m²',...
    blue);


summaryCard(dc,1,3,...
    'ENERGY RESIDUAL AT 0°C',...
    'F(0) = Q_{gain} - Q_{loss}',...
    B.residual,...
    'W/m²',...
    orange);


%% Detailed Thermal Balance Calculations

% All calculations use NASA experimental conditions.
% The original numerical model remains unchanged.
%
% Heat fluxes are evaluated at Ts = 0 deg C
% with a trial complete-freezing fraction of 1.

RN = B.R;

Ts_validation = 0;


%% Obtain the Numerical Parameters

% Independently calculated NASA simulation results

mImp_validation = RN.m_imp;

hc_validation = RN.hc;

Trec_validation = RN.Trec;

Tinf_validation = B.T;

V_validation = B.V;


% Mass transfer parameters evaluated at Ts = 0 C

hm_validation = RN.hm(Ts_validation);

rhoVs_validation = RN.rho_v_s(Ts_validation);

rhoVinf_validation = RN.rho_v_inf;


% Sublimation mass flux

mSub_validation = hm_validation * ...
    (rhoVs_validation-rhoVinf_validation);


%% Main Calculation Container

calcPanel = uipanel(dg,...
    'BackgroundColor',light,...
    'BorderType','none');

calcPanel.Layout.Row = 3;


calcGrid = uigridlayout(calcPanel,[6 2]);

calcGrid.RowHeight = {...
    35,...
    210,...
    210,...
    35,...
    210,...
    280};

calcGrid.ColumnWidth = {'1x','1x'};

calcGrid.Padding = [0 0 0 0];

calcGrid.RowSpacing = 10;
calcGrid.ColumnSpacing = 12;

calcGrid.BackgroundColor = light;


%% Heat Gains Heading

gainHeading = uilabel(calcGrid,...
    'Text','01 | HEAT GAIN CALCULATIONS',...
    'FontSize',19,...
    'FontWeight','bold',...
    'FontColor',red);

gainHeading.Layout.Row = 1;
gainHeading.Layout.Column = [1 2];


%% Heat Gain and Loss Names

heatNames = {

    'Latent heat of freezing'

    'Droplet kinetic energy'

    'Aerodynamic heating'

    'Ice sensible heat'

    'Forced convection'

    'Water sensible heat'

    'Sublimation heat transfer'

    };


%% Governing Equations

heatEquations = {

    'q''''_{freeze} = m''''_{imp} L_f'

    'q''''_{KE} = 0.5 m''''_{imp} V^2'

    'q''''_{aero} = h_c (T_{rec} - T_\infty)'

    'q''''_{ice} = m''''_{imp} c_{p,i}(T_f-T_s)'

    'q''''_{conv} = h_c(T_s-T_\infty)'

    'q''''_{imp} = m''''_{imp} c_{p,w}(T_f-T_\infty)'

    'q''''_{sub} = m''''_{sub} L_{sub}'

    };


%% Numerical Substitution for Each Equation

heatSubstitutions = {

    sprintf('(%.7f)(%.0f)',...
    mImp_validation,latentHeat)

    sprintf('0.5(%.7f)(%.2f)^2',...
    mImp_validation,V_validation)

    sprintf('(%.4f)[%.4f - (%.4f)]',...
    hc_validation,Trec_validation,Tinf_validation)

    sprintf('(%.7f)(%.0f)(%.1f - %.1f)',...
    mImp_validation,cpIce,Tf,Ts_validation)

    sprintf('(%.4f)[%.1f - (%.1f)]',...
    hc_validation,Ts_validation,Tinf_validation)

    sprintf('(%.7f)(%.0f)[%.1f - (%.1f)]',...
    mImp_validation,cpWater,Tf,Tinf_validation)

    sprintf('(%.7f)(%.0f)',...
    mSub_validation,latentSub)

    };


%% Numerical Results

% Use the original solver results.
% No independent correction or adjustment is made.

heatResults = B.q;


%% Physical Meaning

heatDescriptions = {

    'Latent heat released by the freezing of impinging water.'

    'Kinetic energy dissipated by impacting water droplets.'

    'Aerodynamic heating due to the recovery temperature.'

    'Sensible heat released as newly formed ice cools.'

    'Heat removed by forced convection to the ambient air.'

    'Energy required to warm supercooled water to freezing.'

    'Latent energy associated with sublimation or deposition.'

    };


%% Heat Losses Heading

lossHeading = uilabel(calcGrid,...
    'Text','02 | HEAT LOSS CALCULATIONS',...
    'FontSize',19,...
    'FontWeight','bold',...
    'FontColor',blue);

lossHeading.Layout.Row = 4;
lossHeading.Layout.Column = [1 2];


%% Card Positions

heatRows = [2 2 3 3 5 5 6];

heatColumns = [1 2 1 2 1 2 1];


%% Construct the Seven Calculation Cards

for j = 1:7

    % Assign colours according to balance classification

    if j <= 4

        termColor = red;

    else

        termColor = blue;

    end


    % White individual calculation card

    termPanel = uipanel(calcGrid,...
        'BackgroundColor',white,...
        'BorderType','none');

    termPanel.Layout.Row = heatRows(j);

    termPanel.Layout.Column = heatColumns(j);


    % Card layout

    termGrid = uigridlayout(termPanel,[5 1]);

    termGrid.RowHeight = {25,32,45,42,'1x'};

    termGrid.Padding = [12 8 12 8];

    termGrid.RowSpacing = 4;

    termGrid.BackgroundColor = white;


    %% Heat transfer mechanism

    uilabel(termGrid,...
        'Text',sprintf('%02d | %s',...
        j,heatNames{j}),...
        'FontSize',15,...
        'FontWeight','bold',...
        'FontColor',navy);


    %% Governing equation

    uilabel(termGrid,...
        'Text',heatEquations{j},...
        'Interpreter','tex',...
        'FontSize',15,...
        'FontColor',navy,...
        'HorizontalAlignment','center');


    %% Numerical substitution

    uilabel(termGrid,...
        'Text',heatSubstitutions{j},...
        'FontSize',14,...
        'FontColor',muted,...
        'HorizontalAlignment','center',...
        'WordWrap','on');


    %% Calculated result

    uilabel(termGrid,...
        'Text',sprintf('%.3f W/m²',...
        heatResults(j)),...
        'FontSize',25,...
        'FontWeight','bold',...
        'FontColor',termColor,...
        'HorizontalAlignment','center');


    %% Physical explanation

    uilabel(termGrid,...
        'Text',heatDescriptions{j},...
        'FontSize',11,...
        'FontColor',muted,...
        'WordWrap','on',...
        'HorizontalAlignment','center');

end

%% 03. Complete Energy Balance

balancePanel = uipanel(calcGrid,...
    'BackgroundColor',white,...
    'BorderType','none');

balancePanel.Layout.Row = 6;
balancePanel.Layout.Column = 2;


balanceGrid = uigridlayout(balancePanel,[7 1]);

balanceGrid.RowHeight = {...
    26,30,30,30,30,45,'1x'};

balanceGrid.Padding = [12 8 12 8];

balanceGrid.RowSpacing = 4;

balanceGrid.BackgroundColor = white;


%% Energy Balance Heading

uilabel(balanceGrid,...
    'Text','03 | COMPLETE ENERGY BALANCE',...
    'FontSize',15,...
    'FontWeight','bold',...
    'FontColor',navy);


%% Total heat gains equation

uilabel(balanceGrid,...
    'Text','Q_gain = q_freeze + q_KE + q_aero + q_ice',...
    'FontSize',13,...
    'FontColor',red,...
    'HorizontalAlignment','center');


%% Total heat gains substitution

uilabel(balanceGrid,...
    'Text',sprintf('%.2f + %.2f + %.2f + %.2f = %.2f',...
    B.q(1),B.q(2),B.q(3),B.q(4),B.gain),...
    'FontSize',13,...
    'FontWeight','bold',...
    'FontColor',red,...
    'HorizontalAlignment','center',...
    'WordWrap','on');


%% Total heat losses equation

uilabel(balanceGrid,...
    'Text','Q_loss = q_conv + q_imp + q_sub',...
    'FontSize',13,...
    'FontColor',blue,...
    'HorizontalAlignment','center');


%% Total heat losses substitution

uilabel(balanceGrid,...
    'Text',sprintf('%.2f + %.2f + %.2f = %.2f',...
    B.q(5),B.q(6),B.q(7),B.loss),...
    'FontSize',13,...
    'FontWeight','bold',...
    'FontColor',blue,...
    'HorizontalAlignment','center',...
    'WordWrap','on');


%% Energy residual

uilabel(balanceGrid,...
    'Text',sprintf('F(0) = %.2f - %.2f = %.2f W/m²',...
    B.gain,B.loss,B.residual),...
    'FontSize',17,...
    'FontWeight','bold',...
    'FontColor',orange,...
    'HorizontalAlignment','center',...
    'WordWrap','on');


%% Explain the residual

if B.residual > 0

    balanceMessage = [...
        'Positive residual: insufficient predicted cooling ' ...
        'for complete freezing.'];

else

    balanceMessage = [...
        'Non-positive residual: complete freezing is ' ...
        'thermally feasible at the freezing boundary.'];

end


uilabel(balanceGrid,...
    'Text',balanceMessage,...
    'FontSize',12,...
    'FontColor',muted,...
    'WordWrap','on',...
    'HorizontalAlignment','center');


%% Retain the names used in the existing thermal graph

heatTerms = heatNames;


%% Thermal Contributions Graph

thermalPanel = uipanel(dg,...
    'BackgroundColor',white,...
    'BorderType','none');

thermalPanel.Layout.Row = 4;

thermalGrid = uigridlayout(thermalPanel,[1 1]);

thermalGrid.Padding = [12 10 12 10];

axThermal = uiaxes(thermalGrid);

axThermal.FontSize = 12;


bb = bar(axThermal,B.q/1000,...
    'FaceColor','flat',...
    'EdgeColor','none');

bb.CData = [
    repmat(red,4,1)
    repmat(blue,3,1)
    ];

axThermal.XTick = 1:7;

axThermal.XTickLabel = {
    'Freezing'
    'Kinetic'
    'Aerodynamic'
    'Ice sensible'
    'Convection'
    'Water sensible'
    'Sublimation'
    };

ylabel(axThermal,'Heat flux (kW/m²)');

title(axThermal,...
    'Thermal Balance at Ts = 0°C and Trial f = 1');

grid(axThermal,'on');

xtickangle(axThermal,15);



%% Experimental Freezing Fraction Comparison

freezePanel = uipanel(dg,...
    'BackgroundColor',white,...
    'BorderType','none');

freezePanel.Layout.Row = 5;


freezeGrid = uigridlayout(freezePanel,[1 1]);

freezeGrid.RowHeight = {'1x'};
freezeGrid.ColumnWidth = {'1x'};
freezeGrid.Padding = [12 10 12 10];

freezeGrid.BackgroundColor = white;


axFreeze = uiaxes(freezeGrid);

axFreeze.Layout.Row = 1;
axFreeze.Layout.Column = 1;

axFreeze.FontSize = 12;
axFreeze.BackgroundColor = white;


%% Experimental and Numerical Values

% First value: experimentally derived freezing
% fraction reported by NASA.
%
% Second value: diagnostic freezing fraction
% independently calculated by our MATLAB model.

freezeValues = [

    B.fMeasured
    B.fDiagnostic

    ];


%% Construct Comparison Graph

bb = bar(axFreeze,freezeValues,...
    'FaceColor','flat',...
    'EdgeColor','none',...
    'BarWidth',0.5);


bb.CData = [

    grey
    blue

    ];


axFreeze.XTick = [1 2];

axFreeze.XTickLabel = {

    'NASA experimentally derived'
    'Our MATLAB diagnostic'

    };


ylabel(axFreeze,'Freezing fraction');

title(axFreeze,{...
    'Experimental vs Numerical Freezing Fraction',...
    sprintf('Percentage difference = %.3f%%',...
    B.errorFreezingExperimental)});


ylim(axFreeze,[0 1.20]);

hold(axFreeze,'on');


% Complete-freezing boundary

yline(axFreeze,1,'--',...
    'Complete freezing limit',...
    'Color',green,...
    'LineWidth',1.3);


grid(axFreeze,'on');

axFreeze.GridAlpha = 0.12;


%% Numerical Labels

for j = 1:2

    text(axFreeze,j,...
        freezeValues(j)+0.035,...
        sprintf('%.5f',freezeValues(j)),...
        'HorizontalAlignment','center',...
        'FontSize',14,...
        'FontWeight','bold',...
        'Color',navy);

end

%% Diagnostic Freezing Fraction Calculation

fNote = uilabel(dg,...
    'Text',sprintf([...
        'Diagnostic freezing capacity at Ts = 0°C:\n' ...
        'f* = 1 - F(0)/q_freeze = 1 - %.3f / %.3f = %.5f'],...
        B.residual,...
        B.R.q_freeze,...
        B.fCapacity),...
    'FontSize',16,...
    'FontWeight','bold',...
    'FontColor',navy,...
    'WordWrap','on');

fNote.Layout.Row = 6;


%% Energy Balance Residual

residualPanel = uipanel(dg,...
    'BackgroundColor',white,...
    'BorderType','none');

residualPanel.Layout.Row = 7;

residualGrid = uigridlayout(residualPanel,[1 1]);

residualGrid.Padding = [12 10 12 10];

axResidual = uiaxes(residualGrid);

axResidual.FontSize = 12;


trialTemperature = -60:0.25:0;

NASAResidual = arrayfun(...
    B.R.energyBalance,...
    trialTemperature);


plot(axResidual,...
    trialTemperature,...
    NASAResidual/1000,...
    'Color',blue,...
    'LineWidth',2.5);

hold(axResidual,'on');

yline(axResidual,0,'--',...
    'Thermal equilibrium',...
    'Color',green);


if isfinite(B.R.Ts)

    plot(axResidual,...
        B.R.Ts,...
        B.R.energyResidual/1000,'o',...
        'MarkerSize',10,...
        'MarkerFaceColor',green,...
        'MarkerEdgeColor','white');

else

    plot(axResidual,...
        0,B.residual/1000,'o',...
        'MarkerSize',10,...
        'MarkerFaceColor',orange,...
        'MarkerEdgeColor','white');

end


xlabel(axResidual,'Surface temperature (°C)');

ylabel(axResidual,'Energy residual (kW/m²)');

title(axResidual,...
    'Complete-Freezing Energy Balance');

xlim(axResidual,[-60 2]);

grid(axResidual,'on');


%% Sensitivity Summary

sg = uigridlayout(dg,[1 2]);

sg.Layout.Row = 8;

sg.ColumnWidth = {'1x','1x'};
sg.Padding = [0 0 0 0];
sg.BackgroundColor = light;


summaryCard(sg,1,1,...
    'CRITICAL CONVECTION COEFFICIENT',...
    'h_{c,critical}',...
    B.criticalHc,...
    'W/m²·K',...
    blue);


summaryCard(sg,1,2,...
    'REQUIRED COUPLED TRANSFER INCREASE',...
    'Sensitivity analysis only',...
    B.requiredIncrease,...
    '%',...
    orange);


%% Final Thermal Diagnostics Note

diagnosticNote = uilabel(dg,...
    'Text',['The diagnostic freezing fraction is calculated ' ...
    'at the freezing-temperature boundary using our dry-surface ' ...
    'energy balance. It is not a full partial-freezing solution. ' ...
    'The sensitivity analysis identifies the additional coupled ' ...
    'heat and mass transfer required to reach complete freezing. ' ...
    'No adjustment is applied to Poinsatte''s correlation.'],...
    'FontSize',12,...
    'FontColor',muted,...
    'WordWrap','on');

diagnosticNote.Layout.Row = 9;


%% Open Validation Tab

validationTabs.SelectedTab = comparisonTab;

drawnow;

%% H8. Animation and Interactive Functions
% Initial exposure time
t = 0;
% Refresh animation at 20 frames per second
clockTimer = timer(...
  'ExecutionMode','fixedSpacing',...
  'Period',0.05,...
  'TimerFcn',@tick);
% Connect simulation controls
play.ButtonPushedFcn = @(~,~)startPlayback();
pauseButton.ButtonPushedFcn = @(~,~)pausePlayback();
restart.ButtonPushedFcn = @(~,~)resetPlayback();
slider.ValueChangingFcn = @(~,event)scrub(event.Value);
slider.ValueChangedFcn = @(~,event)scrub(event.Value);
fig.CloseRequestFcn = @(~,~)closeDashboard();
% Display initial clean airfoil
updateFrame();
% Automatic playback: the exposure animation starts by itself whenever
% the Overview tab is opened, and pauses when another tab is selected.
tabs.SelectionChangedFcn = @(~,event)onTabChanged(event);
if tabs.SelectedTab == overviewTab
  startPlayback();
end
%% Automatic Playback on Tab Selection
  function onTabChanged(event)
      if event.NewValue == overviewTab
          resetPlayback();
          startPlayback();
      elseif event.NewValue == paramTab
          % Redraw the parametric plots once the tab is visible
          pausePlayback();
          refreshParametric();
      else
          pausePlayback();
      end
  end
%% Interactive Energy Equation Display
  function showTerm(termIndex)
      % Update selected equation
      detailTitle.Text = names{termIndex};
      detailEq.Text = eqs{termIndex};
      detailWhy.Text = why{termIndex};
      % Remove previous parameter cards
      delete(detailInputs.Children);
      termCount = numel(energyValues{termIndex});
      detailInputs.ColumnWidth = repmat({'1x'},1,termCount);
      % Select heat gain/loss colour
      if termIndex <= 4
          termColor = red;
          detailType.Text = 'Heat gain term';
      else
          termColor = blue;
          detailType.Text = 'Heat loss term';
      end
      % Create numerical parameter cards
      for paramIndex = 1:termCount
          smallValueCard(detailInputs,1,paramIndex,...
              energySymbols{termIndex}{paramIndex},...
              energyValues{termIndex}(paramIndex),...
              energyUnits{termIndex}{paramIndex},...
              termColor);
      end
      % Display calculated heat flux
      detailResult.Text = sprintf('%.3f W/m²',q(termIndex));
      detailResult.FontColor = termColor;
      % Indicate trial calculation when no valid root exists
      if ~validSolution
          detailType.Text = ...
              'Trial calculation at 0°C - Not an equilibrium result';
      elseif q(termIndex) < 0
          detailType.Text = ...
              'Negative value: heat transfer direction is reversed';
      end
  end
%% Start Simulation
  function startPlayback()
      if ~growing
          return;
      end
      if t >= duration
          t = 0;
          updateFrame();
      end
      if strcmp(clockTimer.Running,'off')
          start(clockTimer);
      end
  end
%% Pause Simulation
  function pausePlayback()
      if isvalid(clockTimer)
          if strcmp(clockTimer.Running,'on')
              stop(clockTimer);
          end
      end
  end
%% Restart Simulation
  function resetPlayback()
      pausePlayback();
      t = 0;
      updateFrame();
  end
%% Manually Adjust Exposure Time
  function scrub(newTime)
      pausePlayback();
      t = max(0,min(duration,newTime));
      updateFrame();
  end
%% Advance Simulation Time
  function tick(~,~)
      t = min(duration,t+0.05*speed.Value);
      updateFrame();
      if t >= duration
          pausePlayback();
      end
  end
%% Update Ice Accretion Simulation
  function updateFrame()
      % Ice thickness at the current exposure time [m]
      delta = growthRate*t;
      % Illustrative spatial ice distribution
      d = delta*shapeFactor;
      % Updated surface coordinates
      xi = xx+d.*nx;
      yi = y+d.*ny;
      % Update both airfoil figures
      for jj = 1:2
          icePatch(jj).XData = [xi fliplr(xi)];
          icePatch(jj).YData = [yi -fliplr(yi)];
          if growing && t > 0
              icePatch(jj).Visible = 'on';
          else
              icePatch(jj).Visible = 'off';
          end
      end
      % Update time counter and slider
      timeLabel.Text = sprintf(...
          'Exposure: %.1f / %g s',t,duration);
      slider.Value = t;
      % Update numerical ice thickness
      thicknessLabel.Text = formatValue(...
          iceValue(growing,delta*1000),'mm');
      % Update growth history
      growthLine.XData = [0 t];
      growthLine.YData = [0 delta*1000];
      growthDot.XData = t;
      growthDot.YData = delta*1000;
      % Hide invalid growth results
      if ~growing
          forecastLine.Visible = 'off';
          growthLine.Visible = 'off';
          growthDot.Visible = 'off';
      end
  end
  function applyInputs(newCfg)
      % Rebuild all tabs from one consistent set of inputs.
      pausePlayback();
      try
          ICE_Lab_Expanded(newCfg);
          closeDashboard();
      catch ME
          uialert(fig,ME.message,'Unable to update study');
      end
  end
%% Close Dashboard Safely
  function closeDashboard()
      pausePlayback();
      if isvalid(clockTimer)
          delete(clockTimer);
      end
      delete(fig);
  end
end
%% H.9 Reusable Dashboard Components
%% General Numerical Result Card
function label = resultCard(parent,r,c,name,eq,value,unit,color)
p = uipanel(parent,...
  'BackgroundColor','white',...
  'BorderType','none');
p.Layout.Row = r;
p.Layout.Column = c;
g = uigridlayout(p,[3 1]);
g.RowHeight = {19,'1x',19};
g.Padding = [4 3 4 3];
g.RowSpacing = 2;
g.BackgroundColor = 'white';
% Parameter name
a = uilabel(g,...
  'Text',name,...
  'Interpreter','tex',...
  'HorizontalAlignment','center',...
  'FontSize',12,...
  'FontWeight','bold');
a.Layout.Row = 1;
a.Layout.Column = 1;
% Numerical result
label = uilabel(g,...
  'Text',formatValue(value,unit),...
  'FontSize',20,...
  'FontColor',color,...
  'FontWeight','bold',...
  'HorizontalAlignment','center');
label.Layout.Row = 2;
label.Layout.Column = 1;
% Governing equation
a = uilabel(g,...
  'Text',eq,...
  'Interpreter','tex',...
  'FontSize',11,...
  'HorizontalAlignment','center');
a.Layout.Row = 3;
a.Layout.Column = 1;
end
%% Mass Conservation Equation Card
function massEquationCard(parent,row,titleText,eqText,...
  symbols,vals,units,resultValue,resultUnit,...
  description,color)
navy = [0.08 0.18 0.29];
muted = [0.35 0.47 0.57];
% Outer white card
panel = uipanel(parent,...
  'BackgroundColor','white',...
  'BorderType','none');
panel.Layout.Row = row;
panel.Layout.Column = 1;
% Explicit row heights
% Total = 184 + 20 spacing + 12 padding = 216
g = uigridlayout(panel,[5 1]);
g.RowHeight = {24,27,80,35,18};
g.RowSpacing = 5;
g.Padding = [12 6 12 6];
g.BackgroundColor = 'white';
% Row 1 - Title
a = uilabel(g,...
  'Text',titleText,...
  'FontSize',15,...
  'FontWeight','bold',...
  'FontColor',navy);
a.Layout.Row = 1;
a.Layout.Column = 1;
% Row 2 - Governing equation
a = uilabel(g,...
  'Text',eqText,...
  'Interpreter','tex',...
  'FontSize',15,...
  'FontColor',navy,...
  'HorizontalAlignment','center');
a.Layout.Row = 2;
a.Layout.Column = 1;
% Row 3 - Individual parameter cards
n = numel(vals);
cards = uigridlayout(g,[1 n]);
cards.Layout.Row = 3;
cards.Layout.Column = 1;
cards.RowHeight = {'1x'};
cards.ColumnWidth = repmat({'1x'},1,n);
cards.Padding = [0 0 0 0];
cards.ColumnSpacing = 10;
cards.BackgroundColor = 'white';
for i = 1:n
  smallValueCard(cards,1,i,...
      symbols{i},vals(i),units{i},color);
end
% Row 4 - Final numerical result
a = uilabel(g,...
  'Text',formatValue(resultValue,resultUnit),...
  'FontSize',25,...
  'FontWeight','bold',...
  'FontColor',color,...
  'HorizontalAlignment','center');
a.Layout.Row = 4;
a.Layout.Column = 1;
% Row 5 - Physical explanation
a = uilabel(g,...
  'Text',description,...
  'FontSize',11,...
  'FontColor',muted,...
  'HorizontalAlignment','center');
a.Layout.Row = 5;
a.Layout.Column = 1;
end
%% Small Numerical Parameter Card
function smallValueCard(parent,row,col,symbol,val,unit,color)
paleBlue = [0.92 0.96 0.99];
muted = [0.35 0.47 0.57];
p = uipanel(parent,...
  'BackgroundColor',paleBlue,...
  'BorderType','none');
p.Layout.Row = row;
p.Layout.Column = col;
g = uigridlayout(p,[3 1]);
% Fixed heights ensure numbers cannot be squeezed
g.RowHeight = {18,28,18};
g.Padding = [4 3 4 3];
g.RowSpacing = 2;
g.BackgroundColor = paleBlue;
% Row 1 - Symbol
a = uilabel(g,...
  'Text',symbol,...
  'Interpreter','tex',...
  'FontSize',12,...
  'FontColor',muted,...
  'HorizontalAlignment','center');
a.Layout.Row = 1;
a.Layout.Column = 1;
% Row 2 - Numerical value
if isfinite(val)
  valueText = sprintf('%.6g',val);
else
  valueText = 'N/A';
end
a = uilabel(g,...
  'Text',valueText,...
  'FontSize',18,...
  'FontWeight','bold',...
  'FontColor',color,...
  'HorizontalAlignment','center');
a.Layout.Row = 2;
a.Layout.Column = 1;
% Row 3 - Units
a = uilabel(g,...
  'Text',unit,...
  'FontSize',10,...
  'FontColor',muted,...
  'HorizontalAlignment','center');
a.Layout.Row = 3;
a.Layout.Column = 1;
end
%% Energy Summary Card
function summaryCard(parent,row,col,name,eq,value,unit,color)
p = uipanel(parent,...
  'BackgroundColor','white',...
  'BorderType','none');
p.Layout.Row = row;
p.Layout.Column = col;
g = uigridlayout(p,[3 1]);
g.RowHeight = {25,43,25};
g.Padding = [6 5 6 5];
g.RowSpacing = 3;
g.BackgroundColor = 'white';
% Title
a = uilabel(g,...
  'Text',name,...
  'FontSize',14,...
  'FontWeight','bold',...
  'HorizontalAlignment','center');
a.Layout.Row = 1;
a.Layout.Column = 1;
% Numerical result
a = uilabel(g,...
  'Text',formatValue(value,unit),...
  'FontSize',28,...
  'FontWeight','bold',...
  'FontColor',color,...
  'HorizontalAlignment','center');
a.Layout.Row = 2;
a.Layout.Column = 1;
% Equation
a = uilabel(g,...
  'Text',eq,...
  'Interpreter','tex',...
  'FontSize',13,...
  'HorizontalAlignment','center');
a.Layout.Row = 3;
a.Layout.Column = 1;
end
%% Numerical Formatting Function
function s = formatValue(v,unit)
if isfinite(v)
  if strcmp(unit,'Dimensionless') || strcmp(unit,'-')
      s = sprintf('%.6g',v);
  else
      s = sprintf('%.6g %s',v,unit);
  end
else
  s = 'N/A';
end
end
%% Check Validity of Numerical Results
function v = iceValue(valid,v)
if ~valid
  v = NaN;
end
end
%% Shared numerical model (main case and NASA validation)
function R = solveRimeCase(chord,D_LE,V,LWC,Tinf,dropletDiameter,p)
% Read shared properties
rhoAir = p.rhoAir;
muAir = p.muAir;
kAir = p.kAir;
PrAir = p.PrAir;
cpAir = p.cpAir;
rhoWater = p.rhoWater;
cpWater = p.cpWater;
cpIce = p.cpIce;
latentHeat = p.latentHeat;
latentSub = p.latentSub;
freezingTemperature = p.freezingTemperature;
Dref = p.Dref;
Tref = p.Tref;
Pref = p.Pref;
Pinf = p.Pinf;
RH = p.RH;
Rv = p.Rv;
Tinf_K = Tinf + 273.15;
%% B. Forced Convection and Aerodynamic Heating
% Chord-based Reynolds number
Re_chord = rhoAir * V * chord / muAir;
% Check applicability of Poinsatte's correlation
% No extrapolation is permitted (Dr said that)
if Re_chord < 1.20e6 || Re_chord > 4.52e6
  error('Reynolds number outside experimental range.');
end
% Reynolds number based on leading-edge diameter
Re = rhoAir * V * D_LE / muAir;
% Kinematic viscosity [m^2/s]
nu = muAir / rhoAir;
% Stagnation-point Nusselt number
% Poinsatte's correlation - NASA (2005), Eq. 19
Nu = 1.10 * Re^0.472;
% Convective heat transfer coefficient [W/m^2.K]
hc = Nu * kAir / D_LE;
% Recovery factor (approximation)
recoveryFactor = PrAir^(1/3);
% Recovery temperature [deg C]
Trec = Tinf + recoveryFactor * V^2 / (2*cpAir);
%% C. Droplet Collection Efficiency
% Reynolds number based on droplet diameter
Re_d = rhoAir * V * dropletDiameter / muAir;
% Droplet inertia parameter
K = rhoWater * dropletDiameter^2 * V / ...
  (18 * muAir * D_LE);
% Droplet range correction factor
lambdaRatio = 1 / ...
  (0.8388 + 0.001483*Re_d ...
  + 0.1847*sqrt(Re_d));
% Modified inertia parameter
K0 = 0.125 + lambdaRatio * (K - 0.125);   %note that This is the theoretical critical inertia parameter adopted in the underlying idealized droplet impingement model.
% Below this threshold, the model predicts no inertial droplet impingement at the stagnation point.
% Collection efficiency at the stagnation point
if K0 <= 0.125
  beta = 0;
else
  beta = (1.4 * (K0-0.125)^0.84) / ...
         (1 + 1.4 * (K0-0.125)^0.84);
end
% Impinging water mass flux [kg/m^2.s]
m_imp = beta * LWC * V;
%% D. Convective Mass Transfer and Sublimation
% Film temperature [K]
Tfilm = @(Ts) ((Ts + 273.15) + Tinf_K)/2;
% Mass diffusivity corrected for temperature and pressure
D_AB = @(Ts) Dref * (Tfilm(Ts)/Tref)^1.75 ...
                  * (Pref/Pinf);
% Schmidt number
Sc = @(Ts) nu / D_AB(Ts);
% Lewis number
Le = @(Ts) Sc(Ts) / PrAir;
% Sherwood number using heat-mass transfer analogy
Sh = @(Ts) Nu * (Sc(Ts)/PrAir)^(1/3);
% Convective mass transfer coefficient [m/s]
hm = @(Ts) Sh(Ts) * D_AB(Ts) / D_LE;
% Saturation vapor pressure over ice [Pa]
Psat_ice = @(Ts) 611.2 * exp(22.46*Ts / ...
                            (272.62 + Ts));
% Saturation vapor pressure over liquid water [Pa]
Psat_water = 611.2 * exp(17.62*Tinf / ...
                       (243.12 + Tinf));
% Water vapor concentration in ambient air [kg/m^3]
rho_v_inf = RH * Psat_water / (Rv*Tinf_K);
% Water vapor concentration at ice surface [kg/m^3]
rho_v_s = @(Ts) Psat_ice(Ts) / ...
              (Rv*(Ts + 273.15));
% Sublimation mass flux [kg/m^2.s]
m_sub = @(Ts) hm(Ts) * ...
            (rho_v_s(Ts) - rho_v_inf);
%% E. Energy Balance Terms
Tf = freezingTemperature;
% Heat gains [W/m^2]
% 1. Latent heat released by complete freezing
q_freeze = m_imp * latentHeat;
% 2. Kinetic energy of the impinging droplets
q_KE = 0.5 * m_imp * V^2;
% 3. Aerodynamic heating
q_aero = hc * (Trec - Tinf);
% 4. Sensible heat released by cooling the ice
q_ice_sens = @(Ts) m_imp * cpIce * (Tf-Ts);
% Heat losses [W/m^2]
% 5. Convective heat transfer
q_conv = @(Ts) hc * (Ts - Tinf);
% 6. Sensible heating of the supercooled droplets
q_imp = m_imp * cpWater * (Tf-Tinf);
% 7. Heat transfer due to sublimation
q_sub = @(Ts) m_sub(Ts) * latentSub;
%% F. Numerical Solution of Energy Balance
% Total heat gains
Q_gain = @(Ts) q_freeze + q_KE + ...
             q_aero + q_ice_sens(Ts);
% Total heat losses
Q_loss = @(Ts) q_conv(Ts) + ...
             q_imp + q_sub(Ts);
% Energy balance residual
energyBalance = @(Ts) Q_gain(Ts) - Q_loss(Ts);
% Evaluate at freezing temperature
residualAtZero = energyBalance(Tf);
% Check whether rime ice formation is feasible
if m_imp <= 0
  Ts = NaN;
  icingCondition = 'No droplet collection';
elseif abs(residualAtZero) < 1e-8
  Ts = Tf;
  icingCondition = 'Complete freezing at the limit';
elseif residualAtZero > 0
  Ts = NaN;
  icingCondition = 'Outside rime ice regime';
elseif energyBalance(-60) >= 0
  % Find the surface temperature numerically
  Ts = fzero(energyBalance, [-60 Tf]);
  icingCondition = 'Rime ice - Complete freezing';
else
  Ts = NaN;
  icingCondition = 'No solution within temperature bounds';
end
%% G. Mass Balance and Verification
if isfinite(Ts)
  % Sublimation mass flux at the solved temperature
  sublimationFlux = m_sub(Ts);
  % Net ice accumulation [kg/m^2.s]
  m_ice = m_imp - sublimationFlux;
  % Complete freezing of impinging droplets
  freezingFraction = 1;
  % Check mass conservation
  massResidual = m_imp - m_ice - sublimationFlux;
  % Check energy conservation
  energyResidual = energyBalance(Ts);
  if m_ice <= 0
      icingCondition = 'No positive net ice accumulation';
  end
else
  sublimationFlux = NaN;
  m_ice = NaN;
  freezingFraction = NaN;
  massResidual = NaN;
  energyResidual = NaN;
end
% Return scalars and temperature-dependent function handles
R.Re_chord = Re_chord;
R.Re = Re;
R.Nu = Nu;
R.nu = nu;
R.recoveryFactor = recoveryFactor;
R.Trec = Trec;
R.Re_d = Re_d;
R.K = K;
R.K0 = K0;
R.Tfilm = Tfilm;
R.D_AB = D_AB;
R.Sc = Sc;
R.Sh = Sh;
R.Le = Le;
R.hm = hm;
R.rho_v_s = rho_v_s;
R.rho_v_inf = rho_v_inf;
R.m_imp = m_imp;
R.sublimationFlux = sublimationFlux;
R.m_ice = m_ice;
R.freezingFraction = freezingFraction;
R.massResidual = massResidual;
R.energyResidual = energyResidual;
R.icingCondition = icingCondition;
R.Ts = Ts;
R.hc = hc;
R.beta = beta;
R.Tf = Tf;
R.q_freeze = q_freeze;
R.q_KE = q_KE;
R.q_aero = q_aero;
R.q_ice_sens = q_ice_sens;
R.q_conv = q_conv;
R.q_imp = q_imp;
R.q_sub = q_sub;
R.energyBalance = energyBalance;
R.residualAtZero = residualAtZero;
end
%% Shared NACA 0012 geometry
function [x,y,nx,ny] = nacaGeometry(chord,N)
% Cosine-spaced coordinates, closed trailing edge, zero camber.
x = chord*(1-cos(linspace(0,pi,N)))/2;
X = x/chord;
y = 5*0.12*chord*(0.2969*sqrt(X)-0.1260*X ...
  -0.3516*X.^2+0.2843*X.^3-0.1036*X.^4);
slope = 5*0.12*(0.2969./(2*sqrt(max(X,eps)))-0.1260 ...
  -2*0.3516*X+3*0.2843*X.^2-4*0.1036*X.^3);
nx = -slope./sqrt(1+slope.^2);
ny = 1./sqrt(1+slope.^2);
nx(1) = -1;
ny(1) = 0;
end
%% Thermal validation diagnostics
function C = thermalDiagnostic(R,c,V,T,LWC,d,t,betaRef,fRef,fMeasured,deltaRef,rhoIce)
C.c = c; C.V = V; C.T = T; C.LWC = LWC; C.d = d; C.t = t;
C.betaRef = betaRef; C.fRef = fRef; C.fMeasured = fMeasured;
C.deltaRef = deltaRef; C.R = R;
Tf = R.Tf;
% All fluxes evaluated at the complete-freezing boundary, Ts = Tf.
C.q = [R.q_freeze; R.q_KE; R.q_aero; R.q_ice_sens(Tf); ...
     R.q_conv(Tf); R.q_imp; R.q_sub(Tf)];
C.gain = sum(C.q(1:4));
C.loss = sum(C.q(5:7));
C.residual = C.gain-C.loss;
C.fCapacity = NaN;
C.fDiagnostic = NaN;
if R.q_freeze > 0
  C.fCapacity = 1-C.residual/R.q_freeze;
  % Bounded diagnostic only: retains dry-surface vapor assumptions.
  C.fDiagnostic = max(0,min(1,C.fCapacity));
end
C.deltaConditional = R.m_imp*t/rhoIce;
C.deltaFull = NaN;
if isfinite(R.Ts) && isfinite(R.m_ice) && R.m_ice > 0
  C.deltaFull = R.m_ice*t/rhoIce;
end
C.rimeAccepted = isfinite(R.Ts) && R.freezingFraction == 1;
end
%% H.10 Study input editor
function makeInputPanel(parent,cfg,p,onApply,navy,blue,light)
% Pressure is fixed internally at 101.325 kPa; not a user input.
g = uigridlayout(parent,[11 3]);
g.RowHeight = {42,42,66,66,66,66,66,66,65,44,65};
g.ColumnWidth = {'1.4x','1x','1x'}; g.BackgroundColor = light;
g.Padding = [24 18 24 18]; g.Scrollable = 'on';
a=uilabel(g,'Text','STUDY INPUTS | NACA 0012','FontSize',23,'FontWeight','bold','FontColor',navy); a.Layout.Row=1; a.Layout.Column=[1 3];
a=uilabel(g,'Text','Edit the conditions and select Apply & Recalculate. NASA inputs remain independent.','WordWrap','on','FontColor',navy); a.Layout.Row=2; a.Layout.Column=[1 3];
idx=[1 2 3 4 5 7];
labels={'Chord length c','Airspeed V','Air temperature T_inf','Liquid water content LWC','Droplet size MVD','Exposure duration'};
units={'m','m/s','deg C','g/m^3','micrometers','s'};
f=gobjects(1,6); hints=gobjects(1,6);
for j=1:6
  a=uilabel(g,'Text',labels{j},'HorizontalAlignment','right','FontSize',14); a.Layout.Row=j+2; a.Layout.Column=1;
  fieldGrid=uigridlayout(g,[2 1]); fieldGrid.Layout.Row=j+2; fieldGrid.Layout.Column=2;
  fieldGrid.RowHeight={30,20}; fieldGrid.Padding=[0 3 0 3]; fieldGrid.RowSpacing=3; fieldGrid.BackgroundColor=light;
  f(j)=uieditfield(fieldGrid,'numeric','Value',cfg(idx(j)),'FontSize',14);
  hints(j)=uilabel(fieldGrid,'FontSize',10,'FontColor',[.43 .52 .60]);
  a=uilabel(g,'Text',units{j},'FontSize',14); a.Layout.Row=j+2; a.Layout.Column=3;
  f(j).ValueChangedFcn=@(~,~)refresh();
end
a=uilabel(g,'Text','Angle of attack = 0 deg (locked)','FontWeight','bold','FontColor',navy); a.Layout.Row=9; a.Layout.Column=1;
msg=uilabel(g,'WordWrap','on','FontColor',navy); msg.Layout.Row=9; msg.Layout.Column=[2 3];
b=uibutton(g,'Text','Apply & Recalculate','BackgroundColor',blue,'FontColor','white','FontWeight','bold','ButtonPushedFcn',@(~,~)apply()); b.Layout.Row=10; b.Layout.Column=[1 2];
r=uibutton(g,'Text','Reset inputs','ButtonPushedFcn',@(~,~)reset()); r.Layout.Row=10; r.Layout.Column=3;
a=uilabel(g,'Text',['Ranges are study settings; the chord and speed limits follow Poinsatte Reynolds applicability. ' ...
  'Complete freezing is checked separately. Atmospheric pressure is fixed internally.'],'WordWrap','on','FontColor',navy); a.Layout.Row=11; a.Layout.Column=[1 3];
refresh();
  function z=readInputs()
      z=cfg; z(6)=101.325;
      for k=1:6, z(idx(k))=f(k).Value; end
  end
  function refresh()
      z=readInputs(); [ok,why]=checkInputs(z,p);
      if z(2)>0, hints(1).Text=sprintf('Re range: %.3f - %.3f m',1.20e6*p.muAir/(p.rhoAir*z(2)),4.52e6*p.muAir/(p.rhoAir*z(2))); else, hints(1).Text='Enter positive airspeed'; end
      if z(1)>0, hints(2).Text=sprintf('Re range: %.2f - %.2f m/s',1.20e6*p.muAir/(p.rhoAir*z(1)),4.52e6*p.muAir/(p.rhoAir*z(1))); else, hints(2).Text='Enter positive chord'; end
      hints(3).Text='Study range: -20 to -2 deg C';
      hints(4).Text='Study range: 0.2 - 1.5 g/m^3';
      hints(5).Text='Study range: 10 - 50 micrometers';
      hints(6).Text='Any positive duration (s)';
      if ok, b.Enable='on'; msg.FontColor=[.12 .50 .33]; else, b.Enable='off'; msg.FontColor=[.75 .32 .19]; end
      msg.Text=why;
  end
  function apply()
      z=readInputs(); [ok,~]=checkInputs(z,p); if ok, onApply(z); end
  end
  function reset()
      z=[1 30 -20 .60 20 101.325 1000];
      for k=1:6, f(k).Value=z(idx(k)); end
      refresh();
  end
end
%% Input and Reynolds applicability checks
function [ok,msg] = checkInputs(z,p)
ok=false;
if numel(z)~=7 || any(~isfinite(z)) || any(z([1 2 4 5 6 7])<=0) || z(3)>-2 || z(3)<-20 || z(4)<.2 || z(4)>1.5 || z(5)<10 || z(5)>50
  msg='Use positive chord, speed and duration; temperature -20 to -2 C, LWC 0.2-1.5 and MVD 10-50.'; return
end
rho=1.3333*z(6)/101.325;
lo=1.20e6*p.muAir/(rho*z(1)); hi=4.52e6*p.muAir/(rho*z(1));
Re=rho*z(2)*z(1)/p.muAir;
ok=Re>=1.20e6 && Re<=4.52e6;
msg=sprintf('Re_c = %.3g | Allowed speed: %.2f to %.2f m/s',Re,lo,hi);
if ~ok, msg=['Outside correlation range. ' msg]; end
end
%% H.11 Parametric Study Dashboard
function refreshFcn = makeParametricPanel(parent,cfg,p,rhoIce,navy,blue,light)
% Dashboard colours (same family as the other tabs)
white = [1 1 1];
red = [0.75 0.32 0.19];
green = [0.12 0.50 0.33];
muted = [0.35 0.47 0.57];
paleBlue = [0.92 0.96 1.00];
% One colour per input for the comparison chart
lineColors = [0.15 0.49 0.88      % airspeed
  0.96 0.45 0.19                 % temperature
  0.00 0.72 0.58                 % LWC
  0.95 0.65 0.00                 % exposure time
  0.93 0.50 0.67                 % chord
  0.00 0.54 0.09];               % MVD
%% Inputs included in the study
% Order: the four main project plots first, then geometry and droplet size
order = [2 3 4 7 1 5];
names = {'Chord length','Airspeed','Temperature','Liquid water content',...
  'Droplet MVD','Static pressure','Exposure time'};
short = {'Chord','Airspeed','Temperature','LWC','MVD','Pressure','Time'};
units = {'m','m/s','°C','g/m³','µm','kPa','s'};
rho = 1.3333*cfg(6)/101.325;
vmin = 1.20e6*p.muAir/(rho*cfg(1)); vmax = 4.52e6*p.muAir/(rho*cfg(1));
cmin = 1.20e6*p.muAir/(rho*cfg(2)); cmax = 4.52e6*p.muAir/(rho*cfg(2));
% Speed and chord ranges follow the Poinsatte Reynolds number limits
ranges = {linspace(cmin*1.000001,cmax*.999999,41),...
  linspace(vmin*1.000001,vmax*.999999,41),...
  linspace(min(-20,cfg(3)),max(-2,cfg(3)),41),...
  linspace(min(.2,cfg(4)),max(1.5,cfg(4)),41),...
  linspace(min(10,cfg(5)),max(50,cfg(5)),41),[],...
  linspace(0,cfg(7),51)};
%% Run every one-factor sweep
[y0,good0,R0] = sweepPoint(cfg,p,rhoIce);
SX = cell(1,7); SY = cell(1,7); SG = cell(1,7);
for j = order
  xx = unique(sort([ranges{j},cfg(j)]));
  Y = nan(numel(xx),6); good = false(size(xx));
  for k = 1:numel(xx)
      z = cfg; z(j) = xx(k);
      [Y(k,:),good(k)] = sweepPoint(z,p,rhoIce);
  end
  SX{j} = xx; SY{j} = Y; SG{j} = good;
end
%% Local sensitivity at the selected condition (central difference)
sens = nan(1,7);
for j = order
  if j == 3, step = 0.5; else, step = 0.01*abs(cfg(j)); end
  if ~good0 || step <= 0 || y0(1) <= 0, continue; end
  up = cfg; up(j) = cfg(j)+step; dn = cfg; dn(j) = cfg(j)-step;
  [yu,gu] = sweepPoint(up,p,rhoIce); [yd,gd] = sweepPoint(dn,p,rhoIce);
  if gu && gd, dydx = (yu(1)-yd(1))/(2*step);
  elseif gu, dydx = (yu(1)-y0(1))/step;
  elseif gd, dydx = (y0(1)-yd(1))/step;
  else, continue; end
  if j == 3
      sens(j) = dydx/y0(1)*100;        % % change per +1 °C
  else
      sens(j) = dydx*cfg(j)/y0(1);     % % change per +1 %
  end
end
% Maximum LWC that still freezes completely at the selected V and T
lwcCap = NaN;
if ~isempty(R0) && R0.beta > 0
  den = R0.beta*cfg(2)*(p.latentHeat+cfg(2)^2/2-p.cpWater*(-cfg(3)));
  if den > 0
      lwcCap = max(0,1000*(R0.q_conv(0)+R0.q_sub(0)-R0.q_aero)/den);
  end
end
%% Page layout
pg = uigridlayout(parent,[8 1]);
pg.RowHeight = {80,125,32,450,32,440,32,470};
pg.BackgroundColor = light;
pg.Scrollable = 'on';
pg.Padding = [18 14 18 14];
pg.RowSpacing = 10;
% Heading
header = uipanel(pg,'BackgroundColor',navy,'BorderType','none');
header.Layout.Row = 1;
hg = uigridlayout(header,[2 1]);
hg.RowHeight = {35,25}; hg.Padding = [12 5 12 5]; hg.BackgroundColor = navy;
uilabel(hg,'Text','PARAMETRIC STUDY | What controls rime ice thickness',...
  'FontSize',24,'FontWeight','bold','FontColor','white');
uilabel(hg,'Text',sprintf(['Selected condition:  c = %.3g m  |  V = %.3g m/s  |  T = %.3g °C  |  ' ...
  'LWC = %.3g g/m³  |  MVD = %.3g µm  |  t = %.4g s'],cfg(1),cfg(2),cfg(3),cfg(4),cfg(5),cfg(7)),...
  'FontSize',13,'FontColor',[0.75 0.88 0.97]);
%% Key result cards
kpi = uigridlayout(pg,[1 4]);
kpi.Layout.Row = 2;
kpi.ColumnWidth = {'1x','1x','1x','1x'}; kpi.Padding = [0 0 0 0];
kpi.ColumnSpacing = 12; kpi.BackgroundColor = light;
if good0
  kpiCard(kpi,1,'ICE THICKNESS',sprintf('%.2f mm',y0(1)),...
      sprintf('after %.4g s at the selected condition',cfg(7)),blue);
else
  kpiCard(kpi,1,'ICE THICKNESS','No rime',...
      'selected condition is outside rime growth',red);
end
okSens = order(isfinite(sens(order)));
if ~isempty(okSens)
  [~,iMax] = max(abs(sens(okSens))); jTop = okSens(iMax);
  kpiCard(kpi,2,'STRONGEST DRIVER',short{jTop},...
      sensText(sens(jTop),jTop),blue);
else
  kpiCard(kpi,2,'STRONGEST DRIVER','N/A','needs a rime-growth condition',muted);
end
tLim = rimeLimits(SX{3},SY{3},SG{3});
if isempty(tLim)
  if all(SG{3}), tText = 'Full range'; tSub = 'rime from -20 to -2 °C at this V and LWC';
  else, tText = 'None'; tSub = 'no rime at this V and LWC'; end
else
  tText = sprintf('%.1f °C',max(tLim)); tSub = 'warmest temperature that still gives rime';
end
kpiCard(kpi,3,'RIME TEMPERATURE LIMIT',tText,tSub,green);
if isfinite(lwcCap)
  margin = (lwcCap-cfg(4))/cfg(4)*100;
  if margin >= 0, mCol = green; else, mCol = red; end
  kpiCard(kpi,4,'MAX LWC FOR RIME',sprintf('%.2f g/m³',lwcCap),...
      sprintf('%+.0f%% margin over the selected %.2f g/m³',margin,cfg(4)),mCol);
else
  kpiCard(kpi,4,'MAX LWC FOR RIME','N/A','outside the correlation range',muted);
end
%% 01 | Single-input explorer
sectionTitle(pg,3,'01 | EXPLORE ONE INPUT  -  pick an input to see how ice thickness responds',navy);
ex = uigridlayout(pg,[1 2]);
ex.Layout.Row = 4;
ex.ColumnWidth = {260,'1x'}; ex.Padding = [0 0 0 0];
ex.ColumnSpacing = 12; ex.BackgroundColor = light;
% Left: input selector
btnPanel = uipanel(ex,'BackgroundColor',white,'BorderType','none');
bg = uigridlayout(btnPanel,[8 1]);
bg.RowHeight = {28,45,45,45,45,45,45,'1x'};
bg.RowSpacing = 7; bg.Padding = [10 10 10 10]; bg.BackgroundColor = white;
uilabel(bg,'Text','STUDY INPUTS','FontSize',14,'FontWeight','bold','FontColor',navy);
btns = gobjects(1,numel(order));
for i = 1:numel(order)
  j = order(i);
  btns(i) = uibutton(bg,...
      'Text',sprintf('%s   %.3g – %.3g %s   >',short{j},min(SX{j}),max(SX{j}),units{j}),...
      'FontSize',13,'FontWeight','bold',...
      'ButtonPushedFcn',@(~,~)showInput(i));
  btns(i).Layout.Row = i+1;
end
a = uilabel(bg,'Text',['The first four are the main project plots. ' ...
  'Speed and chord ranges follow the Poinsatte Reynolds limits.'],...
  'FontSize',11,'FontColor',muted,'WordWrap','on','VerticalAlignment','top');
a.Layout.Row = 8;
% Right: plot and result strip
pp = uigridlayout(ex,[3 1]);
pp.Layout.Row = 1; pp.Layout.Column = 2;
pp.RowHeight = {'1x',24,92}; pp.Padding = [10 8 10 8];
pp.RowSpacing = 6; pp.BackgroundColor = white;
axMain = uiaxes(pp); axMain.Layout.Row = 1; axMain.FontSize = 12;
axMain.BackgroundColor = white;
% Text under the plot: value of the selected input and the inputs held fixed
condLabel = uilabel(pp,'FontSize',13,'FontColor',navy,'HorizontalAlignment','center');
condLabel.Layout.Row = 2;
strip = uigridlayout(pp,[1 6]);
strip.Layout.Row = 3;
strip.ColumnWidth = {'1x','1x','1x','1x','1x',130};
strip.Padding = [0 0 0 0]; strip.ColumnSpacing = 8; strip.BackgroundColor = white;
stripVal = gobjects(1,5);
stripNames = {'AT YOUR INPUT','THICKNESS RANGE','LOCAL SENSITIVITY','RIME LIMIT','RIME POINTS'};
for k = 1:5
  cp = uipanel(strip,'BackgroundColor',paleBlue,'BorderType','none');
  cp.Layout.Column = k;
  cg = uigridlayout(cp,[2 1]); cg.RowHeight = {20,'1x'};
  cg.Padding = [6 4 6 4]; cg.RowSpacing = 0; cg.BackgroundColor = paleBlue;
  uilabel(cg,'Text',stripNames{k},'FontSize',11,'FontWeight','bold',...
      'FontColor',muted,'HorizontalAlignment','center');
  stripVal(k) = uilabel(cg,'FontSize',16,'FontWeight','bold',...
      'FontColor',navy,'HorizontalAlignment','center','WordWrap','on');
end
exportBtn = uibutton(strip,'Text','Export CSV',...
  'BackgroundColor',blue,'FontColor','white','FontWeight','bold');
exportBtn.Layout.Column = 6;
%% 02 | Head-to-head comparison of all inputs
sectionTitle(pg,5,'02 | HEAD-TO-HEAD  -  every input on one scale',navy);
hh = uigridlayout(pg,[1 2]);
hh.Layout.Row = 6;
hh.ColumnWidth = {'1.55x','1x'}; hh.Padding = [0 0 0 0];
hh.ColumnSpacing = 12; hh.BackgroundColor = light;
% Left: normalised curves
cmpGrid = uigridlayout(hh,[1 1]); cmpGrid.Padding = [10 8 10 8];
cmpGrid.Layout.Row = 1; cmpGrid.Layout.Column = 1;
cmpGrid.BackgroundColor = white;
axCmp = uiaxes(cmpGrid); axCmp.FontSize = 12; axCmp.BackgroundColor = white;
% Right: ranking by local sensitivity
rankPanel = uipanel(hh,'BackgroundColor',white,'BorderType','none');
rk = uigridlayout(rankPanel,[numel(order)+2 1]);
rk.RowHeight = [{28} repmat({46},1,numel(order)) {'1x'}];
rk.RowSpacing = 6; rk.Padding = [12 10 12 10]; rk.BackgroundColor = white;
uilabel(rk,'Text','WHAT MATTERS MOST (at the selected point)',...
  'FontSize',14,'FontWeight','bold','FontColor',navy);
s = sens(order); [~,rankIdx] = sort(abs(s),'descend','MissingPlacement','last');
sMax = max(abs(s(isfinite(s))));
for r = 1:numel(order)
  i = rankIdx(r); j = order(i);
  rowGrid = uigridlayout(rk,[2 3]);
  rowGrid.Layout.Row = r+1;
  rowGrid.RowHeight = {'1x',9}; rowGrid.ColumnWidth = {34,'1x',130};
  rowGrid.Padding = [0 0 0 0]; rowGrid.RowSpacing = 3; rowGrid.ColumnSpacing = 6;
  rowGrid.BackgroundColor = white;
  a = uilabel(rowGrid,'Text',sprintf('#%d',r),'FontSize',17,'FontWeight','bold',...
      'FontColor',lineColors(i,:)); a.Layout.Row = [1 2]; a.Layout.Column = 1;
  a = uilabel(rowGrid,'Text',names{j},'FontSize',13,'FontWeight','bold','FontColor',navy);
  a.Layout.Row = 1; a.Layout.Column = 2;
  a = uilabel(rowGrid,'Text',sensText(s(i),j),'FontSize',12,'FontColor',navy,...
      'HorizontalAlignment','right'); a.Layout.Row = 1; a.Layout.Column = 3;
  % Bar length proportional to |sensitivity|
  if isfinite(s(i)) && ~isempty(sMax) && sMax > 0
      w = max(0.02,min(0.98,abs(s(i))/sMax));
  else
      w = 0.02;
  end
  barGrid = uigridlayout(rowGrid,[1 2]);
  barGrid.Layout.Row = 2; barGrid.Layout.Column = [2 3];
  barGrid.ColumnWidth = {sprintf('%gx',round(w,3)),sprintf('%gx',round(1-w,3))};
  barGrid.Padding = [0 0 0 0]; barGrid.ColumnSpacing = 0; barGrid.BackgroundColor = paleBlue;
  if s(i) >= 0, barCol = blue; else, barCol = red; end
  uipanel(barGrid,'BackgroundColor',barCol,'BorderType','none');
end
a = uilabel(rk,'Text',['Sensitivity = % change in thickness for a 1% increase in the input ' ...
  '(1 °C for temperature). Blue bars thicken the ice, red bars thin it.'],...
  'FontSize',11,'FontColor',muted,'WordWrap','on','VerticalAlignment','top');
a.Layout.Row = numel(order)+2;
%% 03 | Rime operating envelope
sectionTitle(pg,7,'03 | RIME OPERATING ENVELOPE  -  how much water can still freeze completely',navy);
en = uigridlayout(pg,[1 2]);
en.Layout.Row = 8;
en.ColumnWidth = {'1.9x','1x'}; en.Padding = [0 0 0 0];
en.ColumnSpacing = 12; en.BackgroundColor = light;
vv = linspace(vmin*1.000001,vmax*.999999,36);
tt = linspace(min(-20,cfg(3)),max(-2,cfg(3)),37);
cap = nan(numel(tt),numel(vv));
for aidx = 1:numel(tt)
  for bidx = 1:numel(vv)
      z = cfg; z(2) = vv(bidx); z(3) = tt(aidx);
      [~,~,R] = sweepPoint(z,p,rhoIce);
      if ~isempty(R) && R.beta > 0
          den = R.beta*z(2)*(p.latentHeat+z(2)^2/2-p.cpWater*(-z(3)));
          if den > 0
              cap(aidx,bidx) = max(0,1000*(R.q_conv(0)+R.q_sub(0)-R.q_aero)/den);
          end
      end
  end
end
envGrid = uigridlayout(en,[1 1]); envGrid.Padding = [10 8 10 8];
envGrid.Layout.Row = 1; envGrid.Layout.Column = 1;
envGrid.BackgroundColor = white;
axEnv = uiaxes(envGrid); axEnv.FontSize = 12;
% Reading guide card
guidePanel = uipanel(en,'BackgroundColor',white,'BorderType','none');
guidePanel.Layout.Row = 1; guidePanel.Layout.Column = 2;
gg = uigridlayout(guidePanel,[5 1]);
gg.RowHeight = {28,70,40,'1x',60}; gg.Padding = [14 12 14 12];
gg.RowSpacing = 8; gg.BackgroundColor = white;
uilabel(gg,'Text','HOW TO READ IT','FontSize',14,'FontWeight','bold','FontColor',navy);
uilabel(gg,'Text',['Each colour is the largest LWC the surface can freeze completely ' ...
  '(T_s = 0 °C) at that speed and temperature. Darker = more water can freeze.'],...
  'FontSize',12,'FontColor',navy,'WordWrap','on','VerticalAlignment','top');
if isfinite(lwcCap)
  if cfg(4) <= lwcCap
      verdict = 'Selected point: RIME';  vCol = green;
  else
      verdict = 'Selected point: NOT RIME'; vCol = red;
  end
else
  verdict = 'Selected point: N/A'; vCol = muted;
end
uilabel(gg,'Text',verdict,'FontSize',18,'FontWeight','bold','FontColor',vCol);
uilabel(gg,'Text',sprintf(['The dark dot is your condition. Below and to the left of the orange line ' ...
  '(colder or slower) the selected LWC of %.3g g/m³ freezes fully, so the ice is rime. ' ...
  'Above and to the right, some water stays liquid and the rime model no longer applies.'],cfg(4)),...
  'FontSize',12,'FontColor',navy,'WordWrap','on','VerticalAlignment','top');
uilabel(gg,'Text','Chord, MVD and exposure time are held at the selected values.',...
  'FontSize',11,'FontColor',muted,'WordWrap','on','VerticalAlignment','top');
% Draw the plots and open on the airspeed sweep
currentInput = 1;
drawCompare();
drawEnvelope();
showInput(1);
refreshFcn = @refreshAll;
%% Redraw every parametric plot (called when the tab is opened)
  function refreshAll()
      drawCompare();
      drawEnvelope();
      showInput(currentInput);
      drawnow;
  end
%% Head-to-head comparison chart
  function drawCompare()
      cla(axCmp);
      hold(axCmp,'on');
      legendText = {};
      for i = 1:numel(order)
         j = order(i);
         xx = SX{j}; th = SY{j}(:,1);
         xn = (xx-min(xx))/(max(xx)-min(xx))*100;
         if good0 && y0(1) > 0, yv = th/y0(1); else, yv = th; end
         plot(axCmp,xn,yv,'-','LineWidth',2,'Color',lineColors(i,:));
         legendText{end+1} = sprintf('%s (%.3g → %.3g %s)',short{j},min(xx),max(xx),units{j}); %#ok<AGROW>
      end
      if good0 && y0(1) > 0
         yline(axCmp,1,':','Color',[0.4 0.4 0.4],'HandleVisibility','off');
         ylabel(axCmp,'Thickness / selected thickness');
      else
         ylabel(axCmp,'Ice thickness (mm)');
      end
      xlabel(axCmp,'Position within the study range (%)');
      title(axCmp,'Which input changes the ice the most?');
      legend(axCmp,legendText,'Location','northwest','FontSize',10,'Box','off');
      grid(axCmp,'on'); axCmp.GridAlpha = 0.12; xlim(axCmp,[0 100]);
      yl = ylim(axCmp); ylim(axCmp,[0 yl(2)]);
  end
%% Rime operating envelope map
  function drawEnvelope()
      cla(axEnv);
      imagesc(axEnv,vv,tt,cap); axEnv.YDir = 'normal';
      % Single-hue sequential map: light = little water, dark = lots of water
      cmap = interp1([0 0.5 1],[0.80 0.89 0.99; 0.20 0.55 0.88; 0.05 0.24 0.49],linspace(0,1,256));
      colormap(axEnv,cmap);
      cb = colorbar(axEnv); cb.Label.String = 'Maximum LWC for complete freezing (g/m³)';
      hold(axEnv,'on');
      capLevels = [0.2 0.5 1 1.5 2 3];
      capLevels = capLevels(capLevels>min(cap(:)) & capLevels<max(cap(:)));
      if numel(capLevels) == 1, capLevels = [capLevels capLevels]; end
      if ~isempty(capLevels)
         contour(axEnv,vv,tt,cap,capLevels,'LineColor',[0.15 0.15 0.15],'ShowText','on');
      end
      if cfg(4) > min(cap(:)) && cfg(4) < max(cap(:))
         contour(axEnv,vv,tt,cap,[cfg(4) cfg(4)],'LineColor',[0.96 0.45 0.19],'LineWidth',3);
      end
      plot(axEnv,cfg(2),cfg(3),'o','MarkerSize',10,'MarkerFaceColor',navy,'MarkerEdgeColor','white','LineWidth',1.5);
      xlabel(axEnv,'Airspeed (m/s)'); ylabel(axEnv,'Ambient temperature (°C)');
      title(axEnv,sprintf('Orange line = rime boundary for the selected LWC (%.3g g/m³)',cfg(4)));
  end
%% Explorer update
  function showInput(i)
      currentInput = i;
      j = order(i);
      xx = SX{j}; Y = SY{j}; good = SG{j};
      % Highlight the selected input button
      for b = 1:numel(btns)
          if b == i
              btns(b).BackgroundColor = blue; btns(b).FontColor = white;
          else
              btns(b).BackgroundColor = paleBlue; btns(b).FontColor = navy;
          end
      end
      % Main thickness curve
      cla(axMain); hold(axMain,'on');
      plot(axMain,xx,Y(:,1),'-','LineWidth',2.5,'Color',lineColors(i,:));
      iSel = find(xx == cfg(j),1);
      if ~isempty(iSel) && isfinite(Y(iSel,1))
          plot(axMain,cfg(j),Y(iSel,1),'o','MarkerSize',10,...
              'MarkerFaceColor',navy,'MarkerEdgeColor','white','LineWidth',1.5);
          text(axMain,cfg(j),Y(iSel,1),sprintf('  selected: %.2f mm',Y(iSel,1)),...
              'FontSize',11,'FontWeight','bold','Color',navy,...
              'VerticalAlignment','bottom');
      end
      xlim(axMain,[min(xx) max(xx)]);
      yMax = max(Y(:,1),[],'omitnan');
      if isempty(yMax) || ~isfinite(yMax) || yMax <= 0, yMax = 1; end
      ylim(axMain,[0 1.15*yMax]);
      shadeNonRime(axMain,xx,good,red);
      xlabel(axMain,sprintf('%s (%s)',names{j},units{j}));
      ylabel(axMain,'Ice thickness (mm)');
      if any(~good)
          title(axMain,sprintf('Ice thickness vs %s   (red band = no rime growth)',lower(names{j})));
      else
          title(axMain,sprintf('Ice thickness vs %s',lower(names{j})));
      end
      grid(axMain,'on'); axMain.GridAlpha = 0.12;
      % Selected value of this input and the inputs held fixed
      others = setdiff(order,j,'stable');
      heldText = strjoin(arrayfun(@(q)sprintf('%s = %.4g %s',short{q},cfg(q),units{q}),...
          others,'UniformOutput',false),',  ');
      condLabel.Text = sprintf('Initial condition:  %s = %.4g %s   |   held fixed:  %s',...
          short{j},cfg(j),units{j},heldText);
      % Result strip
      if ~isempty(iSel) && isfinite(Y(iSel,1))
          stripVal(1).Text = sprintf('%.2f mm',Y(iSel,1));
      else
          stripVal(1).Text = 'No rime';
      end
      th = Y(good,1);
      if isempty(th)
          stripVal(2).Text = 'No rime';
      else
          stripVal(2).Text = sprintf('%.2f – %.2f mm',min(th),max(th));
      end
      stripVal(3).Text = sensText(sens(j),j);
      lims = rimeLimits(xx,Y,good);
      if isempty(lims)
          if all(good), stripVal(4).Text = 'Rime across range';
          else, stripVal(4).Text = 'No rime in range'; end
      else
          stripVal(4).Text = strjoin(compose(['≈ %.3g ' units{j}],lims),', ');
      end
      stripVal(5).Text = sprintf('%d / %d',nnz(good),numel(good));
      exportBtn.ButtonPushedFcn = @(~,~)exportSweep(names{j},units{j},xx,Y,good);
  end
end
%% Parametric helpers: key result card, section title, sensitivity text
function kpiCard(parent,col,name,value,sub,color)
p = uipanel(parent,'BackgroundColor','white','BorderType','none');
p.Layout.Row = 1; p.Layout.Column = col;
g = uigridlayout(p,[3 1]);
g.RowHeight = {22,'1x',34}; g.Padding = [10 6 10 6];
g.RowSpacing = 2; g.BackgroundColor = 'white';
uilabel(g,'Text',name,'FontSize',12,'FontWeight','bold',...
  'FontColor',[0.35 0.47 0.57],'HorizontalAlignment','center');
uilabel(g,'Text',value,'FontSize',26,'FontWeight','bold',...
  'FontColor',color,'HorizontalAlignment','center');
uilabel(g,'Text',sub,'FontSize',11,'FontColor',[0.35 0.47 0.57],...
  'HorizontalAlignment','center','WordWrap','on');
end
function sectionTitle(parent,row,txt,navy)
a = uilabel(parent,'Text',txt,'FontSize',16,'FontWeight','bold','FontColor',navy);
a.Layout.Row = row;
end
function s = sensText(v,j)
if ~isfinite(v)
  s = 'N/A';
elseif j == 3
  s = sprintf('%+.2f %% per +1 °C',v);
else
  s = sprintf('%+.2f %% per +1 %%',v);
end
end
%% Rime limits: where the 0 °C energy residual crosses zero inside a sweep
function lims = rimeLimits(xx,Y,good)
change = find(diff(double(good(:)'))~=0);
lims = zeros(1,numel(change));
for k = 1:numel(change)
  i1 = change(k); r1 = Y(i1,6); r2 = Y(i1+1,6);
  if isfinite(r1) && isfinite(r2) && sign(r1)~=sign(r2)
      lims(k) = xx(i1)-r1*(xx(i1+1)-xx(i1))/(r2-r1);
  else
      lims(k) = (xx(i1)+xx(i1+1))/2;
  end
end
end
%% Shade sweep regions without positive rime growth
function shadeNonRime(ax,xx,good,color)
bad = ~good(:)';
if ~any(bad), return; end
yl = ax.YLim; ylim(ax,yl);
n = numel(xx); d = diff([0 bad 0]); s0 = find(d==1); e0 = find(d==-1)-1;
for k = 1:numel(s0)
  if s0(k)==1, x1 = xx(1); else, x1 = (xx(s0(k)-1)+xx(s0(k)))/2; end
  if e0(k)==n, x2 = xx(n); else, x2 = (xx(e0(k))+xx(e0(k)+1))/2; end
  ph = patch(ax,[x1 x2 x2 x1],[yl(1) yl(1) yl(2) yl(2)],color,...
      'FaceAlpha',0.12,'EdgeColor','none','HandleVisibility','off');
  uistack(ph,'bottom');
end
end
%% Export one sweep to CSV
function exportSweep(name,unit,xx,Y,good)
defaultName=[regexprep(name,'\s','_') '_sweep.csv'];
[file,folder]=uiputfile('*.csv','Save sweep data',defaultName);
if isequal(file,0), return; end
T=table(xx(:),Y(:,1),Y(:,2),Y(:,3),Y(:,4),Y(:,5),Y(:,6),good(:),...
  'VariableNames',{matlab.lang.makeValidName([name '_' unit]),'Thickness_mm','Ts_C',...
  'beta0','hc_W_m2K','f_capped','Residual0_W_m2','RimeGrowth'});
writetable(T,fullfile(folder,file));
end
function [y,good,R]=sweepPoint(z,p,rhoIce)
y=nan(1,6); good=false; R=[];
% Exposure zero is admissible for the parametric time history.
zz=z; zz(7)=max(1,z(7)); [ok,~]=checkInputs(zz,p); if ~ok, return; end
pp=p; pp.Pinf=z(6)*1000; pp.rhoAir=1.3333*z(6)/101.325;
D=2*1.1019*.12^2*z(1);
R=solveRimeCase(z(1),D,z(2),z(4)/1000,z(3),z(5)*1e-6,pp);
y(3)=R.beta; y(4)=R.hc; y(6)=R.residualAtZero;
if R.q_freeze>0, y(5)=max(0,min(1,1-R.residualAtZero/R.q_freeze)); end
if isfinite(R.Ts) && isfinite(R.m_ice) && R.m_ice>0
  good=true; y(1)=R.m_ice*z(7)/rhoIce*1000; y(2)=R.Ts;
end
end

