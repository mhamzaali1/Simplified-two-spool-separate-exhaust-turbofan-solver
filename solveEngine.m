%% AE433 - Two-spool, separate-exhaust turbofan
% Core effective exhaust velocities are used for thrust (JLR 7-40/7-41).
% Jet kinetic-energy flux and reported etaThermal/etaPropulsive use the
% ACTUAL nozzle exit speeds, not the thrust-equivalent effective speeds.
% For underexpanded (choked) nozzles, kinetic-energy flux alone does not
% include residual exhaust-pressure energy: see WpressureExit and
% WcycleWithPressure diagnostics; KE-only etaPropulsive may exceed 100%.
% Nozzle pressure recovery describes losses before expansion.
% Nozzle isentropic efficiency describes additional expansion losses.
% Set etaNozzleCore = etaNozzleBypass = 1 for the original model.
% To use efficiency alone, set the corresponding nozzle recovery to 1.
% If both recovery and efficiency are below 1, their losses are distinct.

function r = solveEngine(p)

    %% Optional nozzle efficiencies (backward compatible with old inputs)
    if ~isfield(p, 'etaNozzleCore')
        p.etaNozzleCore = 1;
    end

    if ~isfield(p, 'etaNozzleBypass')
        p.etaNozzleBypass = 1;
    end

    validateInputs(p)

    %% Gas properties
    R = p.R;
    gammaC = p.gammaC;
    gammaH = p.gammaH;

    cpC = gammaC * R / (gammaC - 1);
    cpH = gammaH * R / (gammaH - 1);

    %% Airflow split at inlet
    mdotCore = p.mdotCore;
    mdotBypass = p.beta * mdotCore;

    % A bypass fan pressure ratio of zero turns the bypass stream off.
    if p.piFanBypass == 0
        mdotBypass = 0;
    end

    mdotAir = mdotCore + mdotBypass;
    beta = mdotBypass / mdotCore;

    %% Freestream a -> 0a
    V = p.Ma * sqrt(gammaC * R * p.Ta);
    T0a = p.Ta * (1 + (gammaC - 1) * p.Ma^2 / 2);
    p0a = p.pa * (T0a / p.Ta)^(gammaC / (gammaC - 1));

    %% Diffuser 0a -> 02
    T02 = T0a;
    p02 = p.piD * p0a;

    % Equivalent diffuser efficiency inferred from pressure recovery.
    if p.Ma > 0
        tempRatioIs = (p02 / p.pa)^((gammaC - 1) / gammaC);
        etaD = (tempRatioIs - 1) / (T02 / p.Ta - 1);
    else
        etaD = NaN;
    end

    %% Core fan 02 -> 08c
    [T08c, p08c, T08cs] = compressor( ...
        T02, p02, p.piFanCore, p.etaFanCore, gammaC);

    %% Bypass fan 02 -> 08b
    if mdotBypass > 0
        [T08b, p08b, T08bs] = compressor( ...
            T02, p02, p.piFanBypass, p.etaFanBypass, gammaC);
    else
        T08b = NaN;
        p08b = NaN;
        T08bs = NaN;
    end

    %% Low-pressure compressor 08c -> 025
    [T025, p025, T025s] = compressor( ...
        T08c, p08c, p.piLPC, p.etaLPC, gammaC);

    %% High-pressure compressor 025 -> 03
    [T03, p03, T03s] = compressor( ...
        T025, p025, p.piHPC, p.etaHPC, gammaC);

    %% Cooling bleed at 03
    mdotBleed = p.b * mdotCore;
    mdotBurnerAir = mdotCore - mdotBleed;

    %% Combustor 03 -> 04
    T04 = p.T04;
    p04 = p.piB * p03;

    fuelNumerator = cpH * T04 - cpC * T03;
    fuelDenominator = p.etaB * p.QR - cpH * T04;
    fBurner = fuelNumerator / fuelDenominator;

    if ~isfinite(fBurner) || fBurner <= 0 || fBurner >= 1
        error('Invalid burner fuel-to-air ratio')
    end

    mdotFuel = fBurner * mdotBurnerAir;
    mdotHot = mdotBurnerAir + mdotFuel;
    mdotTurbine = mdotCore + mdotFuel;
    fCore = mdotFuel / mdotCore;

    %% Cooling-air mixing 03 + 04 -> 04m
    cpMixNumerator = mdotHot * cpH + mdotBleed * cpC;
    cpMix = cpMixNumerator / mdotTurbine;
    gammaMix = cpMix / (cpMix - R);

    enthalpyHot = mdotHot * cpH * T04;
    enthalpyBleed = mdotBleed * cpC * T03;
    T04m = (enthalpyHot + enthalpyBleed) / (mdotTurbine * cpMix);
    p04m = p04;

    %% Shaft work supplied by the turbines
    WfanCore = mdotCore * cpC * (T08c - T02);

    WfanBypass = 0;
    if mdotBypass > 0
        WfanBypass = mdotBypass * cpC * (T08b - T02);
    end

    WLPC = mdotCore * cpC * (T025 - T08c);
    WHPC = mdotCore * cpC * (T03 - T025);

    WshaftHP = WHPC;
    WshaftLP = WfanCore + WfanBypass + WLPC;

    %% High-pressure turbine 04m -> 045
    [T045, p045, T045s] = turbine( ...
        T04m, p04m, WshaftHP, p.etaHPS, p.etaHPT, ...
        mdotTurbine, cpMix, gammaMix);

    %% Low-pressure turbine 045 -> 05
    [T05, p05, T05s] = turbine( ...
        T045, p045, WshaftLP, p.etaLPS, p.etaLPT, ...
        mdotTurbine, cpMix, gammaMix);

    %% Connecting duct 05 -> 06
    T06 = T05;
    p06 = p05;

    %% Core nozzle pressure loss 06 -> 07
    T07 = T06;
    p07 = p.piCoreNozzle * p06;

    %% Core nozzle expansion 07 -> 7 (static exit)
    nzCore = nozzle( ...
        T07, p07, p.pa, mdotTurbine, cpMix, gammaMix, ...
        R, p.etaNozzleCore, p.nozzleChokingModel);

    %% Bypass nozzle pressure loss 08b -> 09
    if mdotBypass > 0
        T09 = T08b;
        p09 = p.piBypassNozzle * p08b;

        %% Bypass nozzle expansion 09 -> 9 (static exit)
        nzBypass = nozzle( ...
            T09, p09, p.pa, mdotBypass, cpC, gammaC, ...
            R, p.etaNozzleBypass, p.nozzleChokingModel);
    else
        T09 = NaN;
        p09 = NaN;
        nzBypass = inactiveNozzle();
    end

    %% Effective exhaust velocities and thrust (JLR Eqs. 7-40, 7-41)
    % Fuel mass is included in the CORE effective velocity.
    % fCore is based on core inlet air, not burner inlet air.
    nzCore.uEff = (1 + fCore) * nzCore.u + nzCore.Fp / mdotCore;

    if mdotBypass > 0
        nzBypass.uEff = nzBypass.u + nzBypass.Fp / mdotBypass;
    end

    Fcore = mdotCore * (nzCore.uEff - V);
    Fbypass = mdotBypass * (nzBypass.uEff - V);
    F = Fcore + Fbypass;

    if ~isfinite(F) || F <= 0
        error('Nonpositive thrust: %.4g N', F)
    end

    % Effective velocity of the full turbofan per unit CORE air mass.
    uEffectiveTotal = nzCore.uEff + beta * nzBypass.uEff;

    %% Net jet mechanical power: kinetic energy + pressure work

    % Actual exhaust kinetic-energy flux
    Winlet = mdotAir * V^2 / 2;
    
    WcoreKinetic   = mdotTurbine * nzCore.u^2 / 2;
    WbypassKinetic = mdotBypass * nzBypass.u^2 / 2;
    
    % Exit pressure-work flux relative to ambient
    Wpressure = nzCore.Fp * nzCore.u ...
              + nzBypass.Fp * nzBypass.u;
    
    % Total jet mechanical power
    Wcycle = WcoreKinetic + WbypassKinetic ...
           - Winlet + Wpressure;
    
    % Fuel and useful propulsive power
    Wfuel   = mdotFuel * p.QR;
    Wuseful = F * V;
    
    % Efficiencies
    etaThermal    = 100 * Wcycle / Wfuel;
    etaPropulsive = 100 * Wuseful / Wcycle;
    etaOverall    = 100 * Wuseful / Wfuel;

  

    %% Save all results - preserve output names used by plotting scripts
    r.inputs = p;
    r.cpCold = cpC;
    r.cpHot = cpH;
    r.cpMix = cpMix;
    r.gammaMix = gammaMix;
    r.etaDiffuserFromPressureRecovery = etaD;

    r.mdotCore = mdotCore;
    r.mdotBypass = mdotBypass;
    r.mdotAir = mdotAir;
    r.mdotBleed = mdotBleed;
    r.mdotBurnerAir = mdotBurnerAir;
    r.mdotFuel = mdotFuel;
    r.mdotHot = mdotHot;
    r.mdotTurbine = mdotTurbine;

    r.betaEffective = beta;
    r.fBurner = fBurner;
    r.fCore = fCore;
    r.Vflight = V;

    %% Station totals, for tables and T-s plots
    stationNames = {'a', 'x2', 'x8c', 'x8b', 'x25', 'x3', ...
                    'x4', 'x4m', 'x45', 'x5', 'x6', 'x7', 'x9'};

    stationT0 = [T0a, T02, T08c, T08b, T025, T03, ...
                 T04, T04m, T045, T05, T06, T07, T09];

    stationP0 = [p0a, p02, p08c, p08b, p025, p03, ...
                 p04, p04m, p045, p05, p06, p07, p09];

    stationMass = [mdotAir, mdotAir, mdotCore, mdotBypass, ...
                   mdotCore, mdotCore, mdotHot, mdotTurbine, ...
                   mdotTurbine, mdotTurbine, mdotTurbine, ...
                   mdotTurbine, mdotBypass];

    for k = 1:numel(stationNames)
        name = stationNames{k};
        r.s.(name).T0 = stationT0(k);
        r.s.(name).p0 = stationP0(k);
        r.s.(name).mdot = stationMass(k);
    end

    r.is.T08cs = T08cs;
    r.is.T08bs = T08bs;
    r.is.T025s = T025s;
    r.is.T03s = T03s;
    r.is.T045s = T045s;
    r.is.T05s = T05s;

    r.nozCore = nzCore;
    r.nozBypass = nzBypass;

    r.WfanCore = WfanCore;
    r.WfanBypass = WfanBypass;
    r.WLPC = WLPC;
    r.WHPC = WHPC;
    r.WshaftHP = WshaftHP;
    r.WshaftLP = WshaftLP;
    r.WgasHPT = WshaftHP / p.etaHPS;
    r.WgasLPT = WshaftLP / p.etaLPS;

    r.Fcore = Fcore;
    r.Fbypass = Fbypass;
    r.F = F;
    r.uEffectiveTotal = uEffectiveTotal;

    % JLR uses F / core air; Q2 and this homework also report F / total air.
    r.specificThrustCore = F / mdotCore;
    r.specificThrustTotal = F / mdotAir;
    r.specificThrust = r.specificThrustTotal;
    r.TSFC = mdotFuel / F;

    r.Wcycle = Wcycle;
    r.Wfuel = Wfuel;
    r.Wuseful = Wuseful;
    r.etaThermal = etaThermal;
    r.etaPropulsive = etaPropulsive;
    r.etaOverall = etaOverall;

    [r.entropy, r.burnerPath] = entropyStates(r);

end


%% Validate inputs
function validateInputs(p)

    gasInputs = [p.Ma, p.Ta, p.pa, p.mdotCore, p.beta, ...
                 p.b, p.QR, p.R, p.gammaC, p.gammaH, p.T04];

    if any(~isfinite(gasInputs))
        error('Gas and flight inputs must be finite')
    end

    if p.Ma < 0 || p.Ta <= 0 || p.pa <= 0 || p.mdotCore <= 0
        error('Invalid flight conditions or core airflow')
    end

    if p.beta < 0 || p.b < 0 || p.b >= 1
        error('Bypass ratio or cooling bleed fraction is invalid')
    end

    if p.QR <= 0 || p.R <= 0 || p.T04 <= 0
        error('Invalid thermodynamic input')
    end

    if p.gammaC <= 1 || p.gammaH <= 1
        error('Specific heat ratios must be greater than one')
    end

    compressorPRs = [p.piFanCore, p.piLPC, p.piHPC];

    if any(compressorPRs < 1)
        error('Active compressor pressure ratios must be at least one')
    end

    if p.piFanBypass ~= 0 && p.piFanBypass < 1
        error('Bypass fan pressure ratio must be zero or at least one')
    end

    recoveries = [p.piD, p.piB, ...
                  p.piCoreNozzle, p.piBypassNozzle];

    if any(~isfinite(recoveries)) || any(recoveries <= 0) ...
            || any(recoveries > 1)
        error('Pressure recoveries must be in (0, 1]')
    end

    efficiencies = [p.etaFanCore, p.etaFanBypass, ...
                    p.etaLPC, p.etaHPC, p.etaB, ...
                    p.etaHPT, p.etaLPT, p.etaHPS, p.etaLPS, ...
                    p.etaNozzleCore, p.etaNozzleBypass];

    if any(~isfinite(efficiencies)) || any(efficiencies <= 0) ...
            || any(efficiencies > 1)
        error('Component efficiencies must be in (0, 1]')
    end

    if ~ismember(p.nozzleChokingModel, [0, 1])
        error('Nozzle model must be 0 or 1')
    end

end


%% Compressor or fan
function [T0out, p0out, T0outS] = compressor(T0in, p0in, PR, eta, gamma)

    T0outS = T0in * PR^((gamma - 1) / gamma);
    T0out = T0in + (T0outS - T0in) / eta;
    p0out = PR * p0in;

end


%% Turbine with shaft mechanical efficiency
function [T0out, p0out, T0outS] = turbine( ...
        T0in, p0in, Wshaft, etaShaft, etaTurbine, mdot, cp, gamma)

    Wgas = Wshaft / etaShaft;
    T0out = T0in - Wgas / (mdot * cp);
    T0outS = T0in - (T0in - T0out) / etaTurbine;

    if ~isfinite(T0out) || min(T0out, T0outS) <= 0
        error('Insufficient turbine energy')
    end

    p0out = p0in * (T0outS / T0in)^(gamma / (gamma - 1));

end


%% Nozzle expansion with isentropic efficiency
function n = nozzle(T0, p0, pa, mdot, cp, gamma, R, eta, mode)

    if p0 <= pa || T0 <= 0
        error('Nozzle stagnation pressure must exceed ambient')
    end

    %% Critical pressure for converging-only nozzle
    % eta = (T0 - Te) / (T0 - Te_s).
    % Solve M_exit = 1 using the actual temperature and velocity.
    % For eta = 1, this becomes the standard isentropic critical ratio.
    criticalBase = 1 - (gamma - 1) / (eta * (gamma + 1));

    if criticalBase > 0
        criticalRatio = criticalBase^(gamma / (gamma - 1));
    else
        % At very low efficiency, sonic flow cannot be reached in
        % this constant-efficiency model.
        criticalRatio = 0;
    end

    criticalPressure = p0 * criticalRatio;

    %% Choose the nozzle exit pressure
    if mode == 0
        % Perfect expansion: validation option, with no choking limit.
        pe = pa;
        choked = NaN;
        criticalRatio = NaN;
        criticalPressure = NaN;
    else
        % Converging-only nozzle: M_exit <= 1.
        pe = max(pa, criticalPressure);
        choked = pa <= criticalPressure;
    end

    %% Isentropic reference at the selected exit pressure
    pressureExponent = (gamma - 1) / gamma;
    TeS = T0 * (pe / p0)^pressureExponent;

    %% Actual expansion using nozzle efficiency (JLR Eq. 7-31)
    enthalpyDropS = cp * (T0 - TeS);
    enthalpyDrop = eta * enthalpyDropS;
    u = sqrt(2 * enthalpyDrop);
    Te = T0 - enthalpyDrop / cp;

    if ~isfinite(u) || ~isfinite(Te) || u <= 0 || Te <= 0
        error('Invalid nozzle exit state')
    end

    %% Exit Mach number, density, area, and pressure thrust
    M = u / sqrt(gamma * R * Te);
    rho = pe / (R * Te);
    A = mdot / (rho * u);
    Fpressure = (pe - pa) * A;

    %% Effective exhaust velocity is assigned in the main engine model
    n.T0 = T0;
    n.p0 = p0;
    n.T = Te;
    n.Ts = TeS;
    n.p = pe;
    n.u = u;
    n.uEff = NaN;
    n.M = M;
    n.rho = rho;
    n.eta = eta;
    n.A = A;
    n.Fp = Fpressure;
    n.choked = choked;
    n.mdot = mdot;
    n.criticalRatio = criticalRatio;

    if mode == 0
        n.criticalPR = NaN;
    elseif criticalRatio > 0
        n.criticalPR = 1 / criticalRatio;
    else
        n.criticalPR = Inf;
    end

    n.criticalPressure = criticalPressure;

end


%% Bypass-off placeholder, preserving the nozzle output structure
function n = inactiveNozzle()

    n.T0 = NaN;
    n.p0 = NaN;
    n.T = NaN;
    n.Ts = NaN;
    n.p = NaN;
    n.u = 0;
    n.uEff = 0;
    n.M = NaN;
    n.rho = NaN;
    n.eta = NaN;
    n.A = 0;
    n.Fp = 0;
    n.choked = NaN;
    n.mdot = 0;
    n.criticalRatio = NaN;
    n.criticalPR = NaN;
    n.criticalPressure = NaN;

end


%% Approximate entropy states and T-s burner path
function [s, path] = entropyStates(r)

    x = r.s;
    R = r.inputs.R;

    % Constant-cp ideal-gas entropy change between stagnation states.
    deltaS = @(a, b, cp) cp * log(b.T0 / a.T0) ...
        - R * log(b.p0 / a.p0);

    %% Diffuser a -> 02
    s.a = 0;
    s.x2 = s.a + deltaS(x.a, x.x2, r.cpCold);

    %% Core fan 02 -> 08c
    s.x8c = s.x2 + deltaS(x.x2, x.x8c, r.cpCold);

    %% LPC 08c -> 025
    s.x25 = s.x8c + deltaS(x.x8c, x.x25, r.cpCold);

    %% HPC 025 -> 03
    s.x3 = s.x25 + deltaS(x.x25, x.x3, r.cpCold);

    %% Burner 03 -> 04 (linear cp approximation)
    % This is an approximate gas-property path, not combustion chemistry.
    theta = linspace(0, 1, 301);
    path.theta = theta;
    path.T = x.x3.T0 + (x.x4.T0 - x.x3.T0) * theta;
    path.p = x.x3.p0 * (x.x4.p0 / x.x3.p0).^theta;
    path.cp = r.cpCold + (r.cpHot - r.cpCold) * theta;
    path.R = R + zeros(size(theta));
    path.gamma = path.cp ./ (path.cp - R);

    dT = x.x4.T0 - x.x3.T0;
    dLnP = log(x.x4.p0 / x.x3.p0);
    dsDtheta = path.cp ./ path.T * dT - R * dLnP;
    path.s = s.x3 + cumtrapz(theta, dsDtheta);
    s.x4 = path.s(end);

    %% Cooling-air mixing 03 + 04 -> 04m
    if r.mdotBleed == 0
        s.x4m = s.x4;
    else
        dsHot = r.cpHot * log(x.x4m.T0 / x.x4.T0) ...
            - R * log(x.x4m.p0 / x.x4.p0);

        dsBleed = r.cpCold * log(x.x4m.T0 / x.x3.T0) ...
            - R * log(x.x4m.p0 / x.x3.p0);

        hotContribution = r.mdotHot * (s.x4 + dsHot);
        bleedContribution = r.mdotBleed * (s.x3 + dsBleed);
        s.x4m = (hotContribution + bleedContribution) / r.mdotTurbine;
    end

    %% HPT 04m -> 045
    s.x45 = s.x4m + deltaS(x.x4m, x.x45, r.cpMix);

    %% LPT 045 -> 05
    s.x5 = s.x45 + deltaS(x.x45, x.x5, r.cpMix);

    %% Duct 05 -> 06
    s.x6 = s.x5;

    %% Core nozzle pressure loss 06 -> 07, then expansion to exit
    s.x7 = s.x6 - R * log(x.x7.p0 / x.x6.p0);
    s.exit7 = s.x7 + r.cpMix * log(r.nozCore.T / x.x7.T0) ...
        - R * log(r.nozCore.p / x.x7.p0);
    s.exit7s = s.x7;

    %% Bypass fan 02 -> 08b, then nozzle 08b -> 09 -> exit
    if r.mdotBypass > 0
        s.x8b = s.x2 + deltaS(x.x2, x.x8b, r.cpCold);
        s.x9 = s.x8b - R * log(x.x9.p0 / x.x8b.p0);
        s.exit9 = s.x9 + r.cpCold * log(r.nozBypass.T / x.x9.T0) ...
            - R * log(r.nozBypass.p / x.x9.p0);
        s.exit9s = s.x9;
    else
        s.x8b = NaN;
        s.x9 = NaN;
        s.exit9 = NaN;
        s.exit9s = NaN;
    end

end
