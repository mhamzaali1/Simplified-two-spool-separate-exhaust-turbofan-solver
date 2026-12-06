%% AE433 - TWO-SPOOL, SEPARATE-EXHAUST TURBOFAN

clearvars; close all; clc;

%% Inputs
% Scalar input = single case; array input = sweep.

p = struct();

% Freestream and airflow
p.Ma            = 0.78;      % Flight Mach number
p.Ta            = 240;       % Ambient temperature (K)
p.pa            = 30e3;      % Ambient pressure (Pa)
p.mdotCore      = 25;        % Core air mass flow rate (kg/s)
p.beta          = 6;         % Bypass ratio

% Pressure ratios (1 = inactive)
p.piD            = 0.985;    % Diffuser pressure recovery
p.piFanCore      = 1;        % Core fan
p.piFanBypass    = 1.45;     % Bypass fan
p.piLPC          = 16;       % Low-pressure compressor
p.piHPC          = 1;        % High-pressure compressor
p.piTotalCore    = [];       % Optional overall core compressor PR
p.piB            = 0.95;     % Burner pressure recovery
p.piCoreNozzle   = 0.98;     % Core nozzle pressure recovery
p.piBypassNozzle = 0.97;     % Bypass nozzle pressure recovery

% Efficiencies
p.etaFanCore      = 1.00;    % Core fan
p.etaFanBypass    = 0.91;    % Bypass fan
p.etaLPC          = 0.88;    % Low-pressure compressor
p.etaHPC          = 1.00;    % High-pressure compressor
p.etaB            = 0.99;    % Burner
p.etaHPT          = 1.00;    % High-pressure turbine
p.etaLPT          = 0.91;    % Low-pressure turbine
p.etaHPS          = 1.00;    % High-pressure shaft
p.etaLPS          = 0.97;    % Low-pressure shaft

% Combustion, cooling, and gas properties
p.T04            = 1530;     % Burner exit stagnation temperature (K)
p.QR             = 43e6;     % Fuel heating value (J/kg)
p.b              = 0;        % Cooling bleed fraction
p.R              = 287;      % Specific gas constant (J/(kg K))
p.gammaC         = 1.40;     % Cold-gas heat capacity ratio
p.gammaH         = 1.33;     % Hot-gas heat capacity ratio

% Nozzle
% 0 = perfectly expanded; 1 = converging-only, check choking
p.nozzleChokingModel = 0;    

% Plots
showPlots = true;

%% Build cases and run solver
[inputs,sweepNames,sweepValues] = makeCases(p);
nCases=numel(inputs);
cases=cell(nCases,1);
errorReason=cell(nCases,1);
for iCase=1:nCases
    try
        cases{iCase}=solveEngine(inputs{iCase});
    catch ME
        errorReason{iCase}=ME.message;
        warning('Case %d failed: %s',iCase,ME.message);
    end
end

%% Results
[cases,caseSummaryTable,totalPressureTable,totalTemperatureTable, ...
    performanceTable,sweepTable]=makeReports(cases,inputs,sweepNames);
format short g
fprintf('\nCASE INPUTS:\n\n'); disp(caseSummaryTable);
fprintf('\nTOTAL PRESSURE, p0 (kPa):\n\n'); disp(totalPressureTable);
fprintf('\nTOTAL TEMPERATURE, T0 (K):\n\n'); disp(totalTemperatureTable);
fprintf('\nENGINE PERFORMANCE:\n\n'); disp(performanceTable);
if showPlots
    makePlots(cases,inputs,sweepNames,sweepValues);
end
