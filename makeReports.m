%% Generate results tables

function [cases,caseSummaryTable,totalPressureTable,totalTemperatureTable,performanceTable,sweepTable]=makeReports(cases,inputs,sweepNames)

    n=numel(cases);
    caseNames=arrayfun(@(k) sprintf('Case_%d',k),1:n,'UniformOutput',false);
    caseSummaryTable=table((1:n).','VariableNames',{'Case'});
    for j=1:numel(sweepNames)
        name=sweepNames{j};
        caseSummaryTable.(name)=cellfun(@(q) q.(name),inputs);
    end
    valid=~cellfun(@isempty,cases);
    if ~all(valid)
        status=repmat({'Failed'},n,1);
        status(valid)=repmat({'OK'},nnz(valid),1);
        caseSummaryTable.Status=categorical(status);
    end
    if ~any(valid), error('No valid turbofan cases were solved.'); end
    
    metricNames={ ...
        'Core thrust (N)'; 'Bypass thrust (N)'; 'Net thrust (N)'; ...
        'Specific thrust (N s/kg)'; 'TSFC (kg/(N s))'; ...
        'Fuel-to-air ratio (burner)'; 'Fuel-to-air ratio (core)'; ...
        'Core exhaust velocity (m/s)'; ...
        'Bypass exhaust velocity (m/s)'; 'Core effective velocity (m/s)'; ...
        'Bypass effective velocity (m/s)'; 'Thermal efficiency (%)'; ...
        'Propulsive efficiency (%)'; 'Overall efficiency (%)'};
    metricNames=[metricNames(1:10); ...
        {'Core nozzle condition';'Bypass nozzle condition'}; metricNames(11:end)];
    metricFields={'Fcore_N','Fbypass_N','F_N','SpecificThrust_N_per_kgs', ...
        'TSFC_kg_per_Ns','fBurner','fCore','u7_m_s','u9_m_s','u7Effective_m_s', ...
        'u9Effective_m_s','etaThermal','etaPropulsive','etaOverall'};
    M=NaN(numel(metricFields),n);
    nozzleConditions=repmat({'Failed'},2,n);
    allLabels={}; allPositions=[];
    
    for k=find(valid(:)).'
        r=cases{k};
        r.displayStations.core=groupedStations(r,'core');
        r.displayStations.bypass=groupedStations(r,'bypass');
        C=r.displayStations.core;
        B=r.displayStations.bypass;
        labels=[cellfun(@(x) ['Core ' x],C.labels,'UniformOutput',false), ...
                cellfun(@(x) ['Bypass ' x],B.labels,'UniformOutput',false)];
        temperature=[C.T B.T].'; pressure=[C.P B.P].';
        flow=[C.massFlow B.massFlow].';
        streams=[repmat({'Core'},numel(C.labels),1); ...
                 repmat({'Bypass'},numel(B.labels),1)];
    
        r.stationTable=table(categorical(streams),categorical([C.labels B.labels].'), ...
            temperature,pressure,flow,'VariableNames', ...
            {'Stream','Station','T0_K','p0_kPa','MassFlow_kg_s'});
        r.totalPressureTable=makeTable(pressure,labels,'Station',{'Case_1'});
        r.totalTemperatureTable=makeTable(temperature,labels,'Station',{'Case_1'});
        r.nozzleTable=makeNozzleTable(r);
    
        if r.mdotBypass>0, ub=r.nozBypass.u; ube=r.nozBypass.uEff;
        else, ub=NaN; ube=NaN; end
        M(:,k)=[r.Fcore;r.Fbypass;r.F;r.specificThrust;r.TSFC; ...
                r.fBurner;r.fCore; ...
                r.nozCore.u;ub;r.nozCore.uEff;ube; ...
                r.etaThermal;r.etaPropulsive;r.etaOverall];
        nozzleConditions(:,k)={nozzleStatus(r,'core');nozzleStatus(r,'bypass')};
        r.nozzleConditions=struct('core',nozzleConditions{1,k}, ...
            'bypass',nozzleConditions{2,k});
        r.performanceTable=makePerformanceTable(M(:,k),nozzleConditions(:,k), ...
            metricNames,{'Case_1'});
        r.units=struct('pressure','Pa (tables in kPa)','temperature','K', ...
            'thrust','N','TSFC','kg/(N*s)','velocity','m/s', ...
            'massFlow','kg/s','power','W','entropy','J/(kg*K)', ...
            'efficiency','dimensionless');
        cases{k}=r;
    
        positions=[C.order B.order+100];
        for j=1:numel(labels)
            if ~any(strcmp(allLabels,labels{j}))
                allLabels{end+1}=labels{j}; %#ok<AGROW>
                allPositions(end+1)=positions(j); %#ok<AGROW>
            end
        end
    end
    [~,ix]=sort(allPositions);
    allLabels=allLabels(ix);
    P=NaN(numel(allLabels),n); T=P;
    for k=find(valid(:)).'
        C=cases{k}.displayStations.core;
        B=cases{k}.displayStations.bypass;
        labels=[cellfun(@(x) ['Core ' x],C.labels,'UniformOutput',false), ...
                cellfun(@(x) ['Bypass ' x],B.labels,'UniformOutput',false)];
        [~,row]=ismember(labels,allLabels);
        P(row,k)=[C.P B.P].';
        T(row,k)=[C.T B.T].';
    end
    totalPressureTable=makeTable(P,allLabels,'Station',caseNames);
    totalTemperatureTable=makeTable(T,allLabels,'Station',caseNames);
    performanceTable=makePerformanceTable(M,nozzleConditions,metricNames,caseNames);
    sweepTable=array2table(M.','VariableNames',metricFields);
    for j=numel(sweepNames):-1:1
        name=sweepNames{j};
        sweepTable=addvars(sweepTable,caseSummaryTable.(name),'Before',1, ...
            'NewVariableNames',name);
    end
end

function seq=groupedStations(r,stream)

    % Merge station labels
    fullCore={'a','x2','x8c','x25','x3','x4','x4m','x45','x5','x6','x7'};
    if strcmp(stream,'core')
        keys=fullCore;
        if r.inputs.b<=1e-10
            keys(strcmp(keys,'x4m'))=[]; % No distinct mixing station without bleed
        end
    else
        keys={'x2','x8b','x9'};
        if r.mdotBypass<=0, keys={}; end
    end
    seq=struct('labels',{{}},'keys',{{}},'firstKeys',{{}}, ...
        'memberKeys',{{}},'T',[],'P',[],'S',[],'massFlow',[],'order',[]);
    i=1;
    while i<=numel(keys)
        members={keys{i}};
        while i<numel(keys) && inactiveLink(r,keys{i},keys{i+1})
            i=i+1;
            members{end+1}=keys{i}; %#ok<AGROW>
        end
        % The representative state is the end of the identical-state group.
        first=members{1}; last=members{end}; st=r.s.(last);
        seq.labels{end+1}=strjoin(regexprep(members,'^x',''),',');
        seq.keys{end+1}=last;
        seq.firstKeys{end+1}=first;
        seq.memberKeys{end+1}=members;
        seq.T(end+1)=st.T0;
        seq.P(end+1)=st.p0/1e3;
        seq.S(end+1)=r.entropy.(last)/1e3;
        flow=cellfun(@(key) r.s.(key).mdot,members);
        if max(flow)-min(flow)<1e-10
            seq.massFlow(end+1)=flow(1);
        else
            % E.g., station 2 is total flow but 8c is core flow.
            seq.massFlow(end+1)=NaN;
        end
        if strcmp(stream,'core')
            start=find(strcmp(fullCore,first),1);
        else
            start=find(strcmp({'x2','x8b','x9'},first),1);
        end
        seq.order(end+1)=start-0.001*numel(members);
        i=i+1;
    end

end

function tf = inactiveLink(r,a,b)

    % link stations across inactive components
    tol = 1e-10;
    switch [a '>' b]
        case 'x2>x8c',  tf = r.inputs.piFanCore <= 1+tol;
        case 'x8c>x25', tf = r.inputs.piLPC <= 1+tol;
        case 'x25>x3',  tf = r.inputs.piHPC <= 1+tol;
        case 'x4>x4m',  tf = r.inputs.b <= tol;
        case 'x4>x45',  tf = r.WshaftHP <= tol;
        case 'x4m>x45', tf = r.WshaftHP <= tol;
        case 'x45>x5',  tf = r.WshaftLP <= tol;
        case 'x5>x6',   tf = true;
        case 'x2>x8b',  tf = r.inputs.piFanBypass <= 1+tol;
        otherwise,      tf = false;
    end

end

function tab=makeTable(data,labels,labelHeader,columnNames)

    tab=array2table(data,'VariableNames',columnNames);
    tab=addvars(tab,categorical(labels(:)),'Before',1, ...
        'NewVariableNames',labelHeader);

end

function tab=makePerformanceTable(data,conditions,labels,caseNames)

    textValues=arrayfun(@(x) sprintf('%.8g',x),data, ...
        'UniformOutput',false);
    textValues=[textValues(1:10,:);conditions;textValues(11:end,:)];
    tab=table(categorical(labels(:)),'VariableNames',{'Parameter'});
    for k=1:numel(caseNames)
        tab.(caseNames{k})=categorical(textValues(:,k));
    end

end

function label=nozzleStatus(r,stream)

    % nozzle exit condition
    if strcmp(stream,'bypass') && r.mdotBypass<=0
        label='Inactive';
    elseif r.inputs.nozzleChokingModel==0
        label='Perfectly expanded';
    else
        if strcmp(stream,'core'), choked=r.nozCore.choked;
        else, choked=r.nozBypass.choked; end
        if choked
            label='Choked';
        else
            label='Perfectly expanded (unchoked)';
        end
    end

end

function tab=makeNozzleTable(r)

    n=r.nozCore; names={'Core'};
    if r.mdotBypass>0
        n=[n r.nozBypass]; names={'Core';'Bypass'};
    end
    tab=table(categorical(names(:)),[n.T]',[n.p]'/1e3, ...
        [n.u]',[n.uEff]',[n.M]',[n.rho]',[n.A]', ...
        [n.Fp]',[n.choked]', ...
        'VariableNames',{'Stream','T_K','p_kPa','Velocity_m_s', ...
        'EffectiveVelocity_m_s','Mach','Density_kg_m3','Area_m2', ...
        'PressureThrust_N','Choked'});

end
