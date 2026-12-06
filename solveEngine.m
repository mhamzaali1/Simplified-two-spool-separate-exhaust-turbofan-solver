%% Full engine cycle

function r=solveEngine(p)

    validateInputs(p);  % check for invalid inputs

    % thermo properties
    R=p.R;
    gc=p.gammaC;
    gh=p.gammaH;
    cc=gc*R/(gc-1);
    ch=gh*R/(gh-1);

    % mass flows
    mc=p.mdotCore;
    mb=p.beta*mc;
    ma=mc+mb;

    % flight conditions
    V=p.Ma*sqrt(gc*R*p.Ta);
    T0a=p.Ta*(1+(gc-1)/2*p.Ma^2);
    p0a=p.pa*(T0a/p.Ta)^(gc/(gc-1));
    T02=T0a; p02=p.piD*p0a;
    if p.Ma>0
        etaD=((p02/p.pa)^((gc-1)/gc)-1)/(T02/p.Ta-1);
    else
        etaD=NaN;
    end
    [T08c,p08c,T08cs]=compress(T02,p02,p.piFanCore,p.etaFanCore,gc);
    if mb>0
        [T08b,p08b,T08bs]=compress(T02,p02,p.piFanBypass,p.etaFanBypass,gc);
    else
        T08b=NaN; p08b=NaN; T08bs=NaN;
    end
    [T025,p025,T025s]=compress(T08c,p08c,p.piLPC,p.etaLPC,gc);
    [T03,p03,T03s]=compress(T025,p025,p.piHPC,p.etaHPC,gc);
    mBleed=p.b*mc; mBurn=mc-mBleed;
    T04=p.T04; p04=p.piB*p03;
    f=(ch*T04-cc*T03)/(p.etaB*p.QR-ch*T04);
    if ~isfinite(f) || f<=0 || f>=1, error('Invalid burner fuel/air ratio.'); end
    mf=f*mBurn; mHot=mBurn+mf; mt=mc+mf;
    cm=(mHot*ch+mBleed*cc)/mt; gm=cm/(cm-R);
    T04m=(mHot*ch*T04+mBleed*cc*T03)/(mt*cm); p04m=p04;
    WfanC=mc*cc*(T08c-T02);
    WfanB=mb*cc*(T08b-T02);
    if mb==0, WfanB=0; end
    WLPC=mc*cc*(T025-T08c); WHPC=mc*cc*(T03-T025);
    W_HP=WHPC; W_LP=WfanC+WfanB+WLPC;
    [T045,p045,T045s]=turbine(T04m,p04m,W_HP,p.etaHPS,p.etaHPT,mt,cm,gm);
    [T05,p05,T05s]=turbine(T045,p045,W_LP,p.etaLPS,p.etaLPT,mt,cm,gm);
    T06=T05; p06=p05; T07=T06; p07=p.piCoreNozzle*p06;
    nzC=nozzle(T07,p07,p.pa,mt,cm,gm,R,p.nozzleChokingModel);
    if mb>0
        T09=T08b; p09=p.piBypassNozzle*p08b;
        nzB=nozzle(T09,p09,p.pa,mb,cc,gc,R,p.nozzleChokingModel);
    else
        T09=NaN; p09=NaN;
        nzB=struct('u',0,'uEff',0,'Fp',0,'T',NaN,'Ts',NaN, ...
            'p',NaN,'A',0,'M',NaN,'rho',NaN,'eta',NaN, ...
            'choked',NaN,'mdot',0,'T0',NaN,'p0',NaN, ...
            'criticalRatio',NaN,'criticalPR',NaN,'criticalPressure',NaN);
    end
    Fc=mt*nzC.u-mc*V+nzC.Fp;
    Fb=mb*(nzB.u-V)+nzB.Fp;
    F=Fc+Fb;
    if ~isfinite(F) || F<=0, error('Nonpositive thrust (%.4g N).',F); end
    nzC.uEff=nzC.u+nzC.Fp/mt;
    if mb>0, nzB.uEff=nzB.u+nzB.Fp/mb; end
    Wcycle=0.5*(mt*nzC.uEff^2+mb*nzB.uEff^2-ma*V^2);
    Wfuel=mf*p.QR; Wuseful=F*V;
    if Wcycle<=0 || Wfuel<=0, error('Invalid jet/fuel power.'); end

    r.inputs=p; r.cpCold=cc; r.cpHot=ch; r.cpMix=cm; r.gammaMix=gm;
    r.etaDiffuserFromPressureRecovery=etaD;
    r.mdotCore=mc; r.mdotBypass=mb; r.mdotAir=ma;
    r.mdotBleed=mBleed; r.mdotBurnerAir=mBurn;
    r.mdotFuel=mf; r.mdotHot=mHot; r.mdotTurbine=mt;
    r.betaEffective=mb/mc; r.fBurner=f; r.fCore=mf/mc; r.Vflight=V;
    keys={'a','x2','x8c','x8b','x25','x3','x4','x4m','x45','x5','x6','x7','x9'};
    T=[T0a,T02,T08c,T08b,T025,T03,T04,T04m,T045,T05,T06,T07,T09];
    P=[p0a,p02,p08c,p08b,p025,p03,p04,p04m,p045,p05,p06,p07,p09];
    M=[ma,ma,mc,mb,mc,mc,mHot,mt,mt,mt,mt,mt,mb];
    for j=1:numel(keys)
        r.s.(keys{j})=struct('T0',T(j),'p0',P(j),'mdot',M(j));
    end
    r.is=struct('T08cs',T08cs,'T08bs',T08bs,'T025s',T025s, ...
        'T03s',T03s,'T045s',T045s,'T05s',T05s);
    r.nozCore=nzC; r.nozBypass=nzB;
    r.WfanCore=WfanC; r.WfanBypass=WfanB; r.WLPC=WLPC; r.WHPC=WHPC;
    r.WshaftHP=W_HP; r.WshaftLP=W_LP;
    r.WgasHPT=W_HP/p.etaHPS; r.WgasLPT=W_LP/p.etaLPS;
    r.Fcore=Fc; r.Fbypass=Fb; r.F=F;
    r.specificThrust=F/ma; r.TSFC=mf/F;
    r.Wcycle=Wcycle; r.WjetEffective=Wcycle;
    r.Wfuel=Wfuel; r.Wuseful=Wuseful;
    r.etaThermal=Wcycle/Wfuel; r.etaPropulsive=Wuseful/Wcycle;
    r.etaOverall=Wuseful/Wfuel;
    [r.entropy,r.burnerPath]=entropyStates(r);
end

function validateInputs(p)
    if p.Ma<0 || p.Ta<=0 || p.pa<=0 || p.mdotCore<=0 || p.beta<0 || ...
            p.b<0 || p.b>=1 || p.QR<=0 || p.R<=0 || ...
            p.gammaC<=1 || p.gammaH<=1 || p.T04<=0
        error('Invalid ambient/thermodynamic input.');
    end
    if p.piFanCore<1 || (p.piFanBypass~=0 && p.piFanBypass<1) || ...
            p.piLPC<1 || p.piHPC<1
        error(['Compressor PR must be >=1;' ...
            'bypass fan PR may be zero to disable bypass.']);
    end
    if any([p.piD p.piB p.piCoreNozzle p.piBypassNozzle]<=0) || ...
       any([p.piD p.piB p.piCoreNozzle p.piBypassNozzle]>1)
        error('Pressure recoveries must be between 0 and 1.');
    end
    eta=[p.etaFanCore p.etaFanBypass p.etaLPC p.etaHPC ...
         p.etaB p.etaHPT p.etaLPT p.etaHPS p.etaLPS];
    if any(eta<=0 | eta>1)
        error('Component efficiencies must be between 0 and 1.');
    end
end

function [To,po,Ts]=compress(T,p,PR,eta,g)
    Ts=T*PR^((g-1)/g);
    To=T+(Ts-T)/eta; po=p*PR;
end

function [To,po,Ts]=turbine(T,p,W,etaS,etaT,m,cp,g)
    To=T-W/(etaS*m*cp);
    Ts=T-(T-To)/etaT;
    if ~isfinite(To) || min(To,Ts)<=0, error('Insufficient turbine energy.'); end
    po=p*(Ts/T)^(g/(g-1));
end

function n=nozzle(T0,p0,pa,m,cp,g,R,mode)
    if p0<=pa || T0<=0, error('Nozzle stagnation pressure <= ambient.'); end
    if mode==0
        pe=pa; choked=NaN; pstar=NaN; crit=NaN;
    else
        crit=(2/(g+1))^(g/(g-1)); pstar=p0*crit;
        pe=max(pa,pstar); choked=pa<=pstar;
    end
    Te=T0*(pe/p0)^((g-1)/g);
    u=sqrt(max(0,2*cp*(T0-Te)));
    if u<=0 || Te<=0, error('Invalid nozzle exit velocity/temperature.'); end
    A=m/(pe/(R*Te)*u); Fp=(pe-pa)*A;
    n=struct('T0',T0,'p0',p0,'T',Te,'Ts',Te,'p',pe,'u',u, ...
        'uEff',NaN,'M',u/sqrt(g*R*Te),'rho',pe/(R*Te), ...
        'eta',1,'A',A,'Fp',Fp,'choked',choked,'mdot',m, ...
        'criticalRatio',crit,'criticalPR',1/crit,'criticalPressure',pstar);
end

function [s,b]=entropyStates(r)
    x=r.s; p=r.inputs; R=p.R;
    ds=@(a,z,c) c*log(z.T0/a.T0)-R*log(z.p0/a.p0);
    s.a=0;
    s.x2=s.a+ds(x.a,x.x2,r.cpCold);
    s.x8c=s.x2+ds(x.x2,x.x8c,r.cpCold);
    s.x25=s.x8c+ds(x.x8c,x.x25,r.cpCold);
    s.x3=s.x25+ds(x.x25,x.x3,r.cpCold);
    % Linear cp and gamma across burner only; approximate T-s entropy path.
    theta=linspace(0,1,151); b.theta=theta;
    b.T=x.x3.T0+(x.x4.T0-x.x3.T0)*theta;
    b.p=x.x3.p0*(x.x4.p0/x.x3.p0).^theta;
    b.cp=r.cpCold+(r.cpHot-r.cpCold)*theta;
    b.gamma=p.gammaC+(p.gammaH-p.gammaC)*theta;
    b.R=b.cp.*(b.gamma-1)./b.gamma;
    if abs(x.x4.T0-x.x3.T0)<1e-9
        b.s=s.x3-cumtrapz(theta,b.R)*log(x.x4.p0/x.x3.p0);
    else
        dsdT=b.cp./b.T-b.R*log(x.x4.p0/x.x3.p0)/(x.x4.T0-x.x3.T0);
        b.s=s.x3+cumtrapz(b.T,dsdT);
    end
    s.x4=b.s(end);
    if r.mdotBleed==0
        s.x4m=s.x4;
    else
        dsHot=r.cpHot*log(x.x4m.T0/x.x4.T0)-R*log(x.x4m.p0/x.x4.p0);
        dsCool=r.cpCold*log(x.x4m.T0/x.x3.T0)-R*log(x.x4m.p0/x.x3.p0);
        s.x4m=(r.mdotHot*(s.x4+dsHot)+ ...
            r.mdotBleed*(s.x3+dsCool))/r.mdotTurbine;
    end
    s.x45=s.x4m+ds(x.x4m,x.x45,r.cpMix);
    s.x5=s.x45+ds(x.x45,x.x5,r.cpMix);
    s.x6=s.x5;
    s.x7=s.x6-R*log(x.x7.p0/x.x6.p0);
    s.exit7=s.x7+r.cpMix*log(r.nozCore.T/x.x7.T0) ...
        -R*log(r.nozCore.p/x.x7.p0);
    s.exit7s=s.x7;
    if r.mdotBypass>0
        s.x8b=s.x2+ds(x.x2,x.x8b,r.cpCold);
        s.x9=s.x8b-R*log(x.x9.p0/x.x8b.p0);
        s.exit9=s.x9+r.cpCold*log(r.nozBypass.T/x.x9.T0) ...
            -R*log(r.nozBypass.p/x.x9.p0);
        s.exit9s=s.x9;
    else
        s.x8b=NaN; s.x9=NaN; s.exit9=NaN; s.exit9s=NaN;
    end
end

