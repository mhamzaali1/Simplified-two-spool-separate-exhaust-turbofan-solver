%% Generate plots

function makePlots(cases,inputs,sweepNames,sweepValues,varargin)

    %% Plot settings: edit colors and legend text here
    cfg.cpColdColor = [0.62 0.75 0.88]; % Dotted cold-air cp pressure lines
    cfg.cpHotColor  = [0.88 0.68 0.58]; % Dotted hot/mixed-gas cp pressure lines
    cfg.cpLineWidth = 2.0; % Dotted isobars and legend samples
    cfg.actualColor = [0 0 0];
    cfg.idealColor  = [0.35 0.35 0.35];
    cfg.legendTSLabels = {'Actual process','Ideal reference', ...
        'Constant p (cold gas)','Constant p (hot gas)'};
    cfg.legendTSLocation = 'northwest';
    cfg.legendStationLocation = 'best';
    cfg.legendFontSize = 12;
    cfg.coreLegendFormat = 'Core, Case %d';
    cfg.bypassLegendFormat = 'Bypass, Case %d';

    valid=find(~cellfun(@isempty,cases));
    if isempty(valid), return; end
    % Optional fifth input from main.m limits station comparison curves.
    stationCases=valid;
    if ~isempty(varargin) && ~isempty(varargin{1})
        maxCurves=max(1,round(varargin{1}));
        if numel(valid)>maxCurves
            stationCases=valid(unique(round(linspace(1,numel(valid),maxCurves))));
        end
    end
    plotStationComparisons(cases,stationCases,cfg);
    plotTS(cases{valid(1)},cfg);
    if ~isempty(sweepNames)
        plotSweep(cases,inputs,sweepNames,sweepValues);
    end

end

function labels=jointLabels(cases,ids,stream)

    labels={}; positions=[];
    for k=ids(:).'
        seq=cases{k}.displayStations.(stream);
        for j=1:numel(seq.labels)
            if ~any(strcmp(labels,seq.labels{j}))
                labels{end+1}=seq.labels{j}; %#ok<AGROW>
                positions(end+1)=seq.order(j); %#ok<AGROW>
            end
        end
    end
    [~,order]=sort(positions);
    labels=labels(order);

end

function plotStationComparisons(cases,valid,cfg)

    ck=jointLabels(cases,valid,'core');
    bk=jointLabels(cases,valid,'bypass');
    cols=get(groot,'DefaultAxesColorOrder');
    styles={'-o','--s','-.d',':^','-v','--<','-.p',':h'};
    figure('Color','w','Name','Turbofan: station T0 and p0', ...
        'Position',[100 100 1650 660]);
    stationPanel([.085 .18 .375 .64],cases,valid,ck,bk,cols(1,:),cols(2,:),styles,'T',cfg);
    stationPanel([.575 .18 .375 .64],cases,valid,ck,bk,cols(1,:),cols(2,:),styles,'P',cfg);

end

function stationPanel(pos,cases,ids,ck,bk,cc,bc,styles,kind,cfg)

    ax1=axes('Position',pos);
    hold(ax1,'on'); grid(ax1,'off'); box(ax1,'on');
    ax1.FontName='Times New Roman'; ax1.FontSize=17;
    xMax=max(numel(ck)-0.5,numel(bk)+0.5);
    xlim(ax1,[-.5 xMax]);
    ax1.XTick=0:numel(ck)-1;
    ax1.XTickLabel=ck;
    ax1.XColor=cc; ax1.YColor=[0 0 0];
    xlabel(ax1,'Core stations','FontSize',18);
    if kind=='T', ylabel(ax1,'T_0 (K)','FontSize',20);
    else, ylabel(ax1,'p_0 (kPa)','FontSize',20); end
    handles=gobjects(0); names={}; yr=[];
    for ii=1:numel(ids)
        k=ids(ii); seq=cases{k}.displayStations.core;
        [~,x]=ismember(seq.labels,ck);
        if kind=='T', y=seq.T; else, y=seq.P; end
        st=styles{mod(ii-1,numel(styles))+1};
        handles(end+1)=plot(ax1,x-1,y,st,'Color',cc, ...
            'LineWidth',1.5,'MarkerSize',6,'MarkerFaceColor','w'); %#ok<AGROW>
        names{end+1}=sprintf(cfg.coreLegendFormat,k); %#ok<AGROW>
        yr=[yr y]; %#ok<AGROW>
    end
    if ~isempty(bk)
        for ii=1:numel(ids)
            k=ids(ii); r=cases{k};
            if r.mdotBypass<=0, continue; end
            st=styles{mod(ii-1,numel(styles))+1};
            handles(end+1)=plot(ax1,NaN,NaN,st,'Color',bc, ...
                'LineWidth',1.5,'MarkerSize',6,'MarkerFaceColor','w'); %#ok<AGROW>
            names{end+1}=sprintf(cfg.bypassLegendFormat,k); %#ok<AGROW>
        end
        ax2=axes('Position',pos,'Color','none','XAxisLocation','top', ...
            'YAxisLocation','right','Box','off');
        hold(ax2,'on'); grid(ax2,'off');
        ax2.FontName='Times New Roman'; ax2.FontSize=17;
        for ii=1:numel(ids)
            k=ids(ii); r=cases{k};
            if r.mdotBypass<=0, continue; end
            seq=r.displayStations.bypass;
            [~,x]=ismember(seq.labels,bk);
            if kind=='T', y=seq.T; else, y=seq.P; end
            st=styles{mod(ii-1,numel(styles))+1};
            plot(ax2,x,y,st,'Color',bc,'LineWidth',1.5, ...
                'MarkerSize',6,'MarkerFaceColor','w');
            yr=[yr y]; %#ok<AGROW>
        end
        ax2.XLim=[-.5 xMax]; ax2.XTick=1:numel(bk);
        ax2.XTickLabel=bk;
        ax2.XColor=bc; ax2.YColor=[0 0 0]; ax2.YTick=[];
        % The transparent axes must not block clicking the legend on ax1.
        ax2.HitTest='off';
        ax2.PickableParts='none';
        xlabel(ax2,'Bypass stations','FontSize',18);
    end
    if ~isempty(yr)
        lo=min(yr); hi=max(yr); dy=max(hi-lo,1);
        lim=[max(0,lo-.12*dy),hi+.12*dy];
        ylim(ax1,lim);
        if ~isempty(bk), ylim(ax2,lim); end
    end
    % An independently selectable/editable legend for BOTH panels.
    % In MATLAB: lgd=findall(gcf,'Type','Legend'); inspect(lgd(1));
    if ~isempty(handles)
        lgd=editableLegend(ax1,handles,names, ...
            cfg.legendStationLocation,cfg);
        if kind=='T'
            setappdata(ancestor(ax1,'figure'),'TemperatureLegend',lgd);
        else
            setappdata(ancestor(ax1,'figure'),'PressureLegend',lgd);
        end
    end
end

function plotTS(r,cfg)
    % Actual cycle versus a FULL ideal (loss-free) engine cycle.
    % a and 7/9 are STATIC states; engine stations 02,...,06 are TOTAL.
    % Design inputs and cold/hot gas properties remain unchanged.
    pIdeal=r.inputs;
    pIdeal.piD=1; pIdeal.piB=1;
    pIdeal.piCoreNozzle=1; pIdeal.piBypassNozzle=1;
    efficiencyNames={'etaFanCore','etaFanBypass','etaLPC','etaHPC', ...
                     'etaB','etaHPT','etaLPT','etaHPS','etaLPS'};
    for j=1:numel(efficiencyNames)
        pIdeal.(efficiencyNames{j})=1;
    end
    ideal=solveEngine(pIdeal);

    hasBypass=r.mdotBypass>0 && ~isempty(r.displayStations.bypass.keys);
    figure('Color','w','Name','Actual and ideal T-s cycles', ...
           'Position',[90 100 1640 720]);
    if hasBypass
        axCore=subplot(1,2,1);
        axBypass=subplot(1,2,2);
    else
        axCore=axes;
    end
    plotStreamTS(axCore,r,ideal,'core',cfg);
    if hasBypass
        plotStreamTS(axBypass,r,ideal,'bypass',cfg);
    end
end

function plotStreamTS(ax,r,ideal,stream,cfg)
    % The grouping comes from makeReports and is identical for both cycles:
    % compressor ratios, bleed fraction, and the shaft loads are prescribed.
    groups=r.displayStations.(stream);
    [keys,firstKeys,labels]=plotKeys(groups,stream);
    [S,T]=cyclePoints(r,keys,stream);
    [Si,Ti]=cyclePoints(ideal,keys,stream);
    if strcmp(stream,'core')
        extraS=[r.burnerPath.s ideal.burnerPath.s]/1e3;
        extraT=[r.burnerPath.T ideal.burnerPath.T];
    else
        extraS=[]; extraT=[];
    end
    tsAxes(ax,[S Si extraS],[T Ti extraT]);
    if strcmp(stream,'core')
        title(ax,'Core stream','FontWeight','normal');
    else
        title(ax,'Bypass stream','FontWeight','normal');
    end

    % Pressure guides are drawn through ACTUAL states, using the cp of
    % the gas at each anchor point. A single ideal-gas isobar family cannot
    % represent both cold air and hot combustion products at all T.
    plotStateIsobars(ax,r,stream,cfg);

    % Solid ACTUAL cycle, dashed complete IDEAL cycle: both a -> nozzle exit.
    drawCycle(ax,r,keys,firstKeys,stream,'-',cfg.actualColor,2.0);
    drawCycle(ax,ideal,keys,firstKeys,stream,'--',cfg.idealColor,1.6);

    % Mark and label ONLY actual cycle stations (including static ends).
    plot(ax,S,T,'o','LineStyle','none', ...
         'Color',cfg.actualColor,'MarkerFaceColor',cfg.actualColor, ...
         'MarkerSize',4.5,'HandleVisibility','off');
    for j=1:numel(labels)
        if j==1 || j==numel(labels)
            location='below';
        else
            location='above';
        end
        labelPoint(ax,S(j),T(j),labels{j},location);
    end

    % Legend samples match the actual cold/hot isobar colors.
    h1=plot(ax,NaN,NaN,'-','Color',cfg.actualColor,'LineWidth',2);
    h2=plot(ax,NaN,NaN,'--','Color',cfg.idealColor,'LineWidth',1.6);
    h3=plot(ax,NaN,NaN,':','Color',cfg.cpColdColor, ...
            'LineWidth',cfg.cpLineWidth);
    legendHandles=[h1 h2 h3];
    legendLabels=cfg.legendTSLabels(1:3);
    if strcmp(stream,'core')
        h4=plot(ax,NaN,NaN,':','Color',cfg.cpHotColor, ...
                'LineWidth',cfg.cpLineWidth);
        legendHandles=[legendHandles h4];
        legendLabels=cfg.legendTSLabels;
    end
    lgd=editableLegend(ax,legendHandles,legendLabels, ...
                       cfg.legendTSLocation,cfg);
    if strcmp(stream,'core')
        setappdata(ancestor(ax,'figure'),'CoreTSLegend',lgd);
    else
        setappdata(ancestor(ax,'figure'),'BypassTSLegend',lgd);
    end
end

function [keys,firstKeys,labels]=plotKeys(groups,stream)
    % Omit internal 0a, 07 and 09 stations on the T-s plots.
    if strcmp(stream,'core')
        keep=~strcmp(groups.keys,'a') & ~strcmp(groups.keys,'x7');
        exitLabel='7';
    else
        keep=~strcmp(groups.keys,'x9');
        exitLabel='9';
    end
    keys=groups.keys(keep);
    firstKeys=groups.firstKeys(keep);
    labels=[{'a'} cellfun(@totalLabel,groups.labels(keep), ...
              'UniformOutput',false) {exitLabel}];
end

function [S,T]=cyclePoints(r,keys,stream)
    % Static a, then stagnation states, then static nozzle exit.
    S=NaN(1,numel(keys)+2); T=S;
    S(1)=staticFreestreamEntropy(r); T(1)=r.inputs.Ta;
    for j=1:numel(keys)
        S(j+1)=r.entropy.(keys{j})/1e3;
        T(j+1)=r.s.(keys{j}).T0;
    end
    if strcmp(stream,'core')
        S(end)=r.entropy.exit7/1e3;
        T(end)=r.nozCore.T;
    else
        S(end)=r.entropy.exit9/1e3;
        T(end)=r.nozBypass.T;
    end
end

function drawCycle(ax,r,keys,firstKeys,stream,lineStyle,color,width)
    % Start at freestream STATIC a, proceed to the first plotted TOTAL state.
    sA=staticFreestreamEntropy(r); TA=r.inputs.Ta;
    a=keys{1};
    plot(ax,[sA r.entropy.(a)/1e3],[TA r.s.(a).T0],lineStyle, ...
         'Color',color,'LineWidth',width,'HandleVisibility','off');

    % Connect each pair of component stations. Use the calculated curved
    % heat-addition path rather than a straight 03-to-04 segment.
    for j=1:numel(keys)-1
        left=keys{j}; right=firstKeys{j+1};
        if strcmp(stream,'core') && strcmp(left,'x3') && strcmp(right,'x4')
            plot(ax,r.burnerPath.s/1e3,r.burnerPath.T,lineStyle, ...
                 'Color',color,'LineWidth',width,'HandleVisibility','off');
        else
            plotPath(ax,r.s.(left),r.s.(right), ...
                r.entropy.(left),r.entropy.(right),color,lineStyle,width);
        end
    end

    % Last TOTAL station -> STATIC exit. The actual line includes any
    % modeled nozzle total-pressure loss; the ideal line has no such loss.
    last=keys{end};
    if strcmp(stream,'core')
        sExit=r.entropy.exit7/1e3; TExit=r.nozCore.T;
    else
        sExit=r.entropy.exit9/1e3; TExit=r.nozBypass.T;
    end
    plot(ax,[r.entropy.(last)/1e3 sExit], ...
         [r.s.(last).T0 TExit],lineStyle,'Color',color, ...
         'LineWidth',width,'HandleVisibility','off');
end

function plotStateIsobars(ax,r,stream,cfg)
    % Plot full-width isobar GUIDES anchored at calculated ACTUAL states.
    % Cold and hot/mixed gas lines have independently configurable colors.
    % Separate gas families can intersect if extrapolated: this is NOT a
    % common-composition thermodynamic pressure map across the combustor.
    sA=staticFreestreamEntropy(r); p=r.inputs;
    % Anchor rows: [entropy (kJ/kg-K), T (K), cp (J/kg-K), p (Pa), family]
    % family=1 for cold air, 2 for hot/mixed turbine gas.
    if strcmp(stream,'core')
        A=[sA,p.Ta,r.cpCold,p.pa,1; ...
           r.entropy.x2/1e3,r.s.x2.T0,r.cpCold,r.s.x2.p0,1; ...
           r.entropy.x3/1e3,r.s.x3.T0,r.cpCold,r.s.x3.p0,1; ...
           r.entropy.x4/1e3,r.s.x4.T0,r.cpHot,r.s.x4.p0,2; ...
           r.entropy.x45/1e3,r.s.x45.T0,r.cpMix,r.s.x45.p0,2; ...
           r.entropy.x6/1e3,r.s.x6.T0,r.cpMix,r.s.x6.p0,2; ...
           r.entropy.exit7/1e3,r.nozCore.T,r.cpMix,r.nozCore.p,2];
        if r.mdotBleed>0
            A=[A; r.entropy.x4m/1e3,r.s.x4m.T0, ...
                r.cpMix,r.s.x4m.p0,2];
        end
    else
        A=[sA,p.Ta,r.cpCold,p.pa,1; ...
           r.entropy.x2/1e3,r.s.x2.T0,r.cpCold,r.s.x2.p0,1; ...
           r.entropy.x8b/1e3,r.s.x8b.T0,r.cpCold,r.s.x8b.p0,1; ...
           r.entropy.exit9/1e3,r.nozBypass.T, ...
               r.cpCold,r.nozBypass.p,1];
    end

    sx=xlim(ax);
    ss=linspace(sx(1),sx(2),450);  % entropy in kJ/(kg K)
    used=zeros(0,5);
    for j=1:size(A,1)
        row=A(j,:);
        if ~all(isfinite(row)) || row(2)<=0 || row(3)<=0
            continue;
        end
        % Omit duplicate isobars for the SAME gas model and pressure.
        % Do not merge cold and hot curves simply because pressures match.
        duplicate=false;
        for m=1:size(used,1)
            if abs(used(m,4)-row(4))<=1e-9*max(1,row(4)) && ...
               abs(used(m,3)-row(3))<=1e-9*max(1,row(3))
                duplicate=true; break;
            end
        end
        if duplicate, continue; end
        used(end+1,:)=row; %#ok<AGROW>
        Tline=row(2).*exp(1000*(ss-row(1))/row(3));
        if row(5)==1
            lineColor=cfg.cpColdColor;
        else
            lineColor=cfg.cpHotColor;
        end
        plot(ax,ss,Tline,':','Color',lineColor, ...
             'LineWidth',cfg.cpLineWidth,'HandleVisibility','off', ...
             'Clipping','on');
    end
end

function sA=staticFreestreamEntropy(r)
    % The solver stores STAGNATION state 0a in r.s.a.
    % Convert that state to static a using the unchanged cold-gas cp and R.
    x=r.s.a; p=r.inputs;
    sA=(r.entropy.a+r.cpCold*log(p.Ta/x.T0) ...
        -p.R*log(p.pa/x.p0))/1e3;
end

function labelPoint(ax,s,T,label,location)
    lim=ylim(ax); offset=.022*diff(lim);
    if strcmp(location,'below')
        offset=-offset; valign='top';
    else
        valign='bottom';
    end
    text(ax,s,T+offset,label,'FontName','Times New Roman', ...
        'FontSize',12,'HorizontalAlignment','center', ...
        'VerticalAlignment',valign,'Color','k','Interpreter','none', ...
        'Clipping','on');
end

function label=totalLabel(groupLabel)
    % Examples: 2,8c -> 02,08c; 5,6 -> 05,06.
    parts=strsplit(groupLabel,',');
    for j=1:numel(parts)
        parts{j}=['0' strtrim(parts{j})];
    end
    label=strjoin(parts,',');
end

function tsAxes(ax,S,T)
    hold(ax,'on'); grid(ax,'off'); box(ax,'on');
    ax.FontName='Times New Roman'; ax.FontSize=16;
    ds=max(max(S)-min(S),.015);
    dt=max(max(T)-min(T),10);
    xlim(ax,[min(S)-.13*ds,max(S)+.17*ds]);
    ylim(ax,[max(0,min(T)-.14*dt),max(T)+.15*dt]);
    xlabel(ax,'Relative entropy, s (kJ/(kg K))');
    ylabel(ax,'Temperature (K)');
end

function plotPath(ax,stA,stB,sA,sB,col,style,width)
    if abs(stA.T0-stB.T0)<1e-9 && abs(sA-sB)<1e-9
        return;
    end
    plot(ax,[sA sB]/1e3,[stA.T0 stB.T0],style, ...
        'Color',col,'LineWidth',width,'HandleVisibility','off');
end

function lgd=editableLegend(ax,handles,labels,location,cfg)
    % Live editable MATLAB legend. Proxy lines allow mixed/overlay axes.
    lgd=legend(ax,handles,labels,'Location',location, ...
        'Box','off','FontSize',cfg.legendFontSize,'Interpreter','none');
    lgd.AutoUpdate='off';
    lgd.HitTest='on';
    lgd.PickableParts='visible';
end

function plotSweep(cases,inputs,names,values)
    ok=find(~cellfun(@isempty,cases));
    if numel(names)==1
        x=cellfun(@(q) q.(names{1}),inputs(ok));
        F=cellfun(@(r) r.F,cases(ok));
        S=cellfun(@(r) r.TSFC,cases(ok));
        [x,ix]=sort(x);
        figure('Color','w','Name','Q6 parameter sweep','Position',[120 120 1400 570]);
        ax1=subplot(1,2,1); plot(ax1,x,F(ix),'-o','LineWidth',1.5); grid(ax1,'on');
        xlabel(ax1,names{1},'Interpreter','none'); ylabel(ax1,'Net thrust (N)');
        ax2=subplot(1,2,2); plot(ax2,x,S(ix),'-s','LineWidth',1.5); grid(ax2,'on');
        xlabel(ax2,names{1},'Interpreter','none'); ylabel(ax2,'TSFC (kg/(N s))');
        set([ax1 ax2],'FontName','Times New Roman','FontSize',17);
    else
        x=unique(values{1}); y=unique(values{2});
        F=NaN(numel(y),numel(x)); S=F;
        for k=ok(:).'
            q=inputs{k}; same=true;
            for j=3:numel(names)
                if q.(names{j})~=inputs{1}.(names{j})
                    same=false; break;
                end
            end
            if ~same, continue; end
            [~,ix]=ismember(q.(names{1}),x);
            [~,iy]=ismember(q.(names{2}),y);
            F(iy,ix)=cases{k}.F;
            S(iy,ix)=cases{k}.TSFC;
        end
        if all(~isfinite(F(:))), return; end
        figure('Color','w','Name','Q6 sweep: first 2-D slice', ...
            'Position',[100 100 1450 620]);
        ax1=subplot(1,2,1); hold(ax1,'on'); grid(ax1,'on');
        ax2=subplot(1,2,2); hold(ax2,'on'); grid(ax2,'on');
        if numel(x)>1 && numel(y)>1
            contourf(ax1,x,y,F,12,'LineColor','none'); colorbar(ax1);
            contourf(ax2,x,y,S,12,'LineColor','none'); colorbar(ax2);
        else
            [X,Y]=meshgrid(x,y);
            scatter(ax1,X(:),Y(:),70,F(:),'filled'); colorbar(ax1);
            scatter(ax2,X(:),Y(:),70,S(:),'filled'); colorbar(ax2);
        end
        xlabel(ax1,names{1},'Interpreter','none');
        ylabel(ax1,names{2},'Interpreter','none');
        title(ax1,'Net thrust (N)','FontWeight','normal');
        xlabel(ax2,names{1},'Interpreter','none');
        ylabel(ax2,names{2},'Interpreter','none');
        title(ax2,'TSFC (kg/(N s))','FontWeight','normal');
        set([ax1 ax2],'FontName','Times New Roman','FontSize',17);
    end
end
