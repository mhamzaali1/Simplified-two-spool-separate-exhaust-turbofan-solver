%% AE433 - TWO-SPOOL, SEPARATE-EXHAUST TURBOFAN

clearvars; close all; clc;

%% Inputs
% Scalar input = single case; array input = sweep.

p = struct();

% Freestream and airflow
p.Ma            = 0.80;      % Flight Mach number
p.Ta            = 250;       % Ambient temperature (K)
p.pa            = 25e3;      % Ambient pressure (Pa)
p.mdotCore      = 30;        % Core air mass flow rate (kg/s)
p.beta          = 4;         % Bypass ratio

% Pressure ratios (1 = inactive)
p.piD            = 0.98;     % Diffuser pressure recovery
p.piFanCore      = 1.4;      % Core fan
p.piFanBypass    = 1.4;      % Bypass fan
p.piLPC          = 2.5;      % Low-pressure compressor
p.piHPC          = 10;       % High-pressure compressor
p.piTotalCore    = [];       % Optional overall core compressor PR
p.piB            = 0.95;     % Burner pressure recovery
p.piCoreNozzle   = 0.97;     % Core nozzle pressure recovery
p.piBypassNozzle = 0.98;     % Bypass nozzle pressure recovery

% Efficiencies
p.etaFanCore      = 0.9;     % Core fan
p.etaFanBypass    = 0.91;    % Bypass fan
p.etaLPC          = 0.9;     % Low-pressure compressor
p.etaHPC          = 0.88;    % High-pressure compressor
p.etaB            = 0.99;    % Burner
p.etaHPT          = 0.9;     % High-pressure turbine
p.etaLPT          = 0.91;    % Low-pressure turbine
p.etaHPS          = 0.98;    % High-pressure shaft
p.etaLPS          = 0.97;    % Low-pressure shaft

% Combustion, cooling, and gas properties
p.T04            = 1550;     % Burner exit stagnation temperature (K)
p.QR             = 43e6;     % Fuel heating value (J/kg)
p.b              = [0.05, 0];        % Cooling bleed fraction
p.R              = 287;      % Specific gas constant (J/(kg K))
p.gammaC         = 1.4;      % Cold-gas heat capacity ratio
p.gammaH         = 1.33;     % Hot-gas heat capacity ratio

% Nozzle
% 0 = perfectly expanded; 1 = converging-only, check choking
p.nozzleChokingModel = 1;    

% Plots
showPlots = true;

% Baseline case for sweep
showBaseline = true;
baselineSpec = struct('piTotalCore', 25, ...
                      'T04', 1550, ...
                       'b', 0);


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

%% Plots
if showPlots

    baseline = [];

    if showBaseline
        pBase = p;

        sweepFields = fieldnames(pBase);
        for j = 1:numel(sweepFields)
            field = sweepFields{j};
            if isnumeric(pBase.(field)) && numel(pBase.(field)) > 1
                pBase.(field) = pBase.(field)(1);
            end
        end

        baseFields = fieldnames(baselineSpec);
        for j = 1:numel(baseFields)
            field = baseFields{j};
            pBase.(field) = baselineSpec.(field);
        end

        if isfield(pBase,'piTotalCore')
            pBase.piHPC = pBase.piTotalCore / pBase.piLPC;
        end

        baseline.input = pBase;
        baseline.result = solveEngine(pBase);
    end

    makePlots(cases,inputs,sweepNames,sweepValues,baseline);

end

