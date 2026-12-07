%% Generate plots

function makePlots(cases,inputs,sweepNames,sweepValues,varargin)

    cfg.cpColdColor = [0 0.4470 0.7410];
    cfg.cpHotColor  = [0.8500 0.3250 0.0980];
    cfg.cpMixColor  = [0.00 0.38 0.18];
    cfg.cpLineWidth = 1.0;
    cfg.actualColor = [0 0 0];
    cfg.legendTSLabels = {'Actual process', ...
        'Constant p (cold gas)','Constant p (hot gas)', ...
        'Constant p (mixed gas)'};
    cfg.legendTSLocation = 'northwest';
    cfg.legendStationLocation = 'best';
    cfg.legendFontSize = 12;
    cfg.coreLegendFormat = 'Core, Case %d';
    cfg.bypassLegendFormat = 'Bypass, Case %d';

    baseline=[];
    maxCurves=[];
    if ~isempty(varargin)
        if isstruct(varargin{1}) && isfield(varargin{1},'input') && ...
                isfield(varargin{1},'result')
            baseline=varargin{1};
            if numel(varargin)>=2, maxCurves=varargin{2}; end
        else
            maxCurves=varargin{1};
        end
    end

    valid=find(~cellfun(@isempty,cases));
    if isempty(valid), return; end
    stationCases=valid;
    if ~isempty(maxCurves)
        maxCurves=max(1,round(maxCurves));
        if numel(valid)>maxCurves
            stationCases=valid(unique(round(linspace(1,numel(valid),maxCurves))));
        end
    end
    plotStationComparisons(cases,stationCases,cfg);
    caseNum = valid(1);
    plotTS(cases{caseNum},cfg,caseNum);
    plotEntropyGeneration(cases{caseNum},cfg,caseNum);

    if ~isempty(sweepNames)
        % 1. Original thrust and TSFC contours (baseline only).
        plotSweep(cases,inputs,sweepNames,sweepValues,baseline);
        % 2. Matching chart finds the interpolated minimum feasible TSFC.
        optimum=plotEngineMatchingChart(cases,inputs,sweepNames,sweepValues,baseline);
        % 3. Show the same interpolated point on the three efficiency maps.
        plotEfficiencySweep(cases,inputs,sweepNames,sweepValues,baseline,optimum);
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
    styles={'--o',':s','-.d',':^','-v','--<','-.p',':h'};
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

        % For a comparison containing a cooling-bleed case, also show
        % station 4m in the no-bleed case. With b=0, 4m = 4 exactly.
        % This affects the comparison curves only, not solver outputs.
        if cases{k}.mdotBleed <= 0 && any(strcmp(ck,'4m')) && ...
                ~any(strcmp(seq.labels,'4m'))
            idx4=find(strcmp(seq.labels,'4'),1);
            idx4m=find(strcmp(ck,'4m'),1);
            if ~isempty(idx4)
                x=[x(1:idx4),idx4m,x(idx4+1:end)];
                y=[y(1:idx4),y(idx4),y(idx4+1:end)];
            end
        end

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

function plotEntropyGeneration(r,cfg,caseNum)

    e=r.entropy;
    rate=[]; labels={}; families={};
    add('02',r.mdotAir*(e.x2-e.a),'cold');
    add('08c',r.mdotCore*(e.x8c-e.x2),'cold');
    add('025',r.mdotCore*(e.x25-e.x8c),'cold');
    add('03',r.mdotCore*(e.x3-e.x25),'cold');
    add('04',r.mdotBurnerAir*(e.x4-e.x3),'hot');
    if r.mdotBleed>0
        mixRate=r.mdotTurbine*e.x4m- ...
            r.mdotHot*e.x4-r.mdotBleed*e.x3;
        add('04m',mixRate,'mixed');
        turbineFamily='mixed';
    else
        turbineFamily='hot';
    end
    add('045',r.mdotTurbine*(e.x45-e.x4m),turbineFamily);
    add('05',r.mdotTurbine*(e.x5-e.x45),turbineFamily);
    add('07',r.mdotTurbine*(e.x7-e.x6),turbineFamily);
    % Bypass stations follow the core stations on the horizontal axis.
    if r.mdotBypass>0
        add('08b',r.mdotBypass*(e.x8b-e.x2),'cold');
        add('09',r.mdotBypass*(e.x9-e.x8b),'cold');
    end
    keep=abs(rate)>1e-8;
    rate=rate(keep); labels=labels(keep); families=families(keep);
    if isempty(rate), return; end
    figure('Color','w', ...
        'Name',sprintf('Case %d: Entropy Generation',caseNum), ...
        'NumberTitle','off', ...
        'Position',[110 130 1320 640]);
    ax=axes('Position',[0.085 0.14 0.87 0.77]);
    hold(ax,'on'); box(ax,'on');
    bars=bar(ax,rate/1000,'FaceColor','flat','EdgeColor','none');
    for j=1:numel(rate)
        switch families{j}
            case 'cold',  bars.CData(j,:)=cfg.cpColdColor;
            case 'hot',   bars.CData(j,:)=cfg.cpHotColor;
            case 'mixed', bars.CData(j,:)=cfg.cpMixColor;
        end
    end
    ax.XTick=1:numel(labels); ax.XTickLabel=labels;
    ax.XTickLabelRotation=0; ax.FontName='Times New Roman';
    ax.FontSize=14;
    xlabel(ax,'Station');
    ylabel(ax,'Entropy generation rate (kW/K)');

    function add(n,v,family)
        if v < -1e-6 && ~strcmp(n,'04')
            warning('Negative calculated entropy generation at %s: %.5g W/K; check entropy reference/model.',n,v);
        end
        labels{end+1}=n;
        rate(end+1)=v;
        families{end+1}=family;
    end

end

function plotTS(r,cfg,caseNum)

    hasBypass=r.mdotBypass>0 && ~isempty(r.displayStations.bypass.keys);
        figure('Color','w', ...
        'Name',sprintf('Case %d: Actual T-s Cycle',caseNum), ...
        'NumberTitle','off', ...
        'Position',[90 100 1640 720]);
    if hasBypass
        axCore=subplot(1,2,1);
        axBypass=subplot(1,2,2);
    else
        axCore=axes;
    end
    plotStreamTS(axCore,r,'core',cfg);
    if hasBypass
        plotStreamTS(axBypass,r,'bypass',cfg);
    end

end

function plotStreamTS(ax,r,stream,cfg)

    groups=r.displayStations.(stream);
    [keys,firstKeys,labels]=plotKeys(groups,stream);
    [S,T]=cyclePoints(r,keys,stream);
    if strcmp(stream,'core')
        extraS=r.burnerPath.s/1e3;
        extraT=r.burnerPath.T;
    else
        extraS=[]; extraT=[];
    end
    tsAxes(ax,[S extraS],[T extraT]);
    if strcmp(stream,'core')
        title(ax,'Core stream','FontWeight','normal');
    else
        title(ax,'Bypass stream','FontWeight','normal');
    end

    % Constant-pressure
    plotStateIsobars(ax,r,stream,cfg);
    drawCycle(ax,r,keys,firstKeys,stream,'-',cfg.actualColor,2.0);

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

    h1=plot(ax,NaN,NaN,'-','Color',cfg.actualColor,'LineWidth',2);
    h2=plot(ax,NaN,NaN,'--','Color',cfg.cpColdColor, ...
            'LineWidth',cfg.cpLineWidth);
    legendHandles=[h1 h2];
    legendLabels=cfg.legendTSLabels(1:2);
    if strcmp(stream,'core')
        h3=plot(ax,NaN,NaN,'--','Color',cfg.cpHotColor, ...
                'LineWidth',cfg.cpLineWidth);
        legendHandles=[legendHandles h3];
        legendLabels=cfg.legendTSLabels(1:3);
        if r.mdotBleed>0
            h4=plot(ax,NaN,NaN,'--','Color',cfg.cpMixColor, ...
                    'LineWidth',cfg.cpLineWidth);
            legendHandles=[legendHandles h4];
            legendLabels=cfg.legendTSLabels;
        end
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

    sA=staticFreestreamEntropy(r); TA=r.inputs.Ta;
    a=keys{1};
    plot(ax,[sA r.entropy.(a)/1e3],[TA r.s.(a).T0],lineStyle, ...
         'Color',color,'LineWidth',width,'HandleVisibility','off');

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

    [keys,~,~]=plotKeys(r.displayStations.(stream),stream);
    p=r.inputs;
    sA=staticFreestreamEntropy(r);
    A=[sA,p.Ta,r.cpCold,p.pa,1];
    for j=1:numel(keys)
        key=keys{j};
        if strcmp(stream,'bypass') || any(strcmp(key,{'a','x2','x8c','x25','x3'}))
            cpState=r.cpCold; family=1;
        elseif strcmp(key,'x4')
            cpState=r.cpHot; family=2;
        elseif r.mdotBleed>0
            % At and after mixing, use mixed-gas cp and dark green guides.
            cpState=r.cpMix; family=3;
        else
            cpState=r.cpHot; family=2;
        end
        st=r.s.(key);
        A(end+1,:)=[r.entropy.(key)/1e3,st.T0,cpState,st.p0,family]; %#ok<AGROW>
    end
    if strcmp(stream,'core')
        nz=r.nozCore; sExit=r.entropy.exit7/1e3;
        if r.mdotBleed>0
            cpExit=r.cpMix; family=3;
        else
            cpExit=r.cpHot; family=2;
        end
    else
        nz=r.nozBypass; cpExit=r.cpCold; sExit=r.entropy.exit9/1e3; family=1;
    end
    A(end+1,:)=[sExit,nz.T,cpExit,nz.p,family];

    sx=xlim(ax);
    ss=linspace(sx(1),sx(2),450);
    used=zeros(0,5);
    for j=1:size(A,1)
        row=A(j,:);
        if ~all(isfinite(row)) || row(2)<=0 || row(3)<=0 || row(4)<=0
            continue;
        end
        % One guide for stations having identical pressure and gas model.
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
        elseif row(5)==2
            lineColor=cfg.cpHotColor;
        else
            lineColor=cfg.cpMixColor;
        end
        plot(ax,ss,Tline,'--','Color',lineColor, ...
             'LineWidth',cfg.cpLineWidth,'HandleVisibility','off', ...
             'Clipping','on');
    end

end

function sA=staticFreestreamEntropy(r)
    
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

    lgd=legend(ax,handles,labels,'Location',location, ...
        'Box','off','FontSize',cfg.legendFontSize,'Interpreter','none');
    lgd.AutoUpdate='off';
    lgd.HitTest='on';
    lgd.PickableParts='visible';

end

function plotSweep(cases,inputs,names,values,baseline)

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
        if ~isempty(baseline)
            markSweepBaseline(ax1,baseline,names,baseline.result.F,'F');
            markSweepBaseline(ax2,baseline,names,baseline.result.TSFC,'TSFC');
        end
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
        if ~isempty(baseline)
            markSweepBaseline(ax1,baseline,names,baseline.result.F,'F');
            markSweepBaseline(ax2,baseline,names,baseline.result.TSFC,'TSFC');
        end
        set([ax1 ax2],'FontName','Times New Roman','FontSize',17);
    end

end


function plotEfficiencySweep(cases,inputs,names,values,baseline,optimum)

    ok=find(~cellfun(@isempty,cases));
    if isempty(ok), return; end
    fields={'etaThermal','etaPropulsive','etaOverall'};
    labels={'Thermal efficiency','Propulsive efficiency','Overall efficiency'};

    figure('Color','w','Name','Q6 sweep: efficiencies', ...
           'NumberTitle','off','Position',[70 100 1770 540]);

    if numel(names)==1
        x=cellfun(@(q) q.(names{1}),inputs(ok));
        [x,idx]=sort(x);
        for j=1:3
            ax=subplot(1,3,j);
            z=cellfun(@(r) r.(fields{j}),cases(ok));
            plot(ax,x,z(idx),'-o','LineWidth',1.7,'MarkerSize',5);
            xlabel(ax,names{1},'Interpreter','none');
            ylabel(ax,'Efficiency (%)');
            title(ax,labels{j},'FontWeight','normal');
            if ~isempty(baseline)
                markSweepBaseline(ax,baseline,names,baseline.result.(fields{j}),'eta');
            end
            if ~isempty(optimum)
                markSweepOptimum(ax,optimum,names,optimum.result.(fields{j}),'eta');
            end
            grid(ax,'off'); box(ax,'off');
            set(ax,'FontName','Times New Roman','FontSize',16);
        end
    else
        x=unique(values{1});
        y=unique(values{2});
        E=NaN(numel(y),numel(x),3);

        % Match plotSweep: only the first 2D slice if more inputs vary.
        for k=ok(:).'
            q=inputs{k}; same=true;
            for m=3:numel(names)
                if q.(names{m})~=inputs{1}.(names{m})
                    same=false; break;
                end
            end
            if ~same, continue; end
            [foundX,ix]=ismember(q.(names{1}),x);
            [foundY,iy]=ismember(q.(names{2}),y);
            if ~foundX || ~foundY, continue; end
            for j=1:3
                E(iy,ix,j)=cases{k}.(fields{j});
            end
        end

        [X,Y]=meshgrid(x,y);
        for j=1:3
            ax=subplot(1,3,j);
            hold(ax,'on');
            Z=E(:,:,j);
            if numel(x)>1 && numel(y)>1 && all(isfinite(Z(:)))
                contourf(ax,x,y,Z,12,'LineColor','none');
            else
                good=isfinite(Z);
                scatter(ax,X(good),Y(good),70,Z(good),'filled');
            end
            colorbar(ax);
            xlabel(ax,names{1},'Interpreter','none');
            ylabel(ax,names{2},'Interpreter','none');
            title(ax,[labels{j} ' (%)'],'FontWeight','normal');
            if ~isempty(baseline)
                markSweepBaseline(ax,baseline,names,baseline.result.(fields{j}),'eta');
            end
            if ~isempty(optimum)
                markSweepOptimum(ax,optimum,names,optimum.result.(fields{j}),'eta');
            end
            grid(ax,'off'); box(ax,'off');
            set(ax,'FontName','Times New Roman','FontSize',16);
        end
    end
    
end



function optimum = plotEngineMatchingChart(cases,inputs,names,values,baseline)

    optimum = [];

    if isempty(baseline) || ~isfield(baseline,'result')
        warning('Matching chart requires a solved baseline.');
        return;
    end

    if numel(names) ~= 2
        warning('Matching chart requires exactly two swept parameters.');
        return;
    end

    Fmin_kN = baseline.result.F/1000;
    TSFCmax = baseline.result.TSFC;

    x = unique(values{1});
    y = unique(values{2});

    nx = numel(x);
    ny = numel(y);

    F = NaN(ny,nx);
    S = NaN(ny,nx);

    fields = {'etaThermal','etaPropulsive','etaOverall'};
    E = NaN(ny,nx,3);

    ok = find(~cellfun(@isempty,cases));

    for k = ok(:).'

        q = inputs{k};

        [foundX,ix] = ismember(q.(names{1}),x);
        [foundY,iy] = ismember(q.(names{2}),y);

        if ~foundX || ~foundY
            continue;
        end

        F(iy,ix) = cases{k}.F/1000;
        S(iy,ix) = cases{k}.TSFC;

        for j = 1:3
            E(iy,ix,j) = cases{k}.(fields{j});
        end
    end

    if nx < 2 || ny < 2 || ...
            any(~isfinite(F(:))) || ...
            any(~isfinite(S(:))) || ...
            any(~isfinite(E(:)))

        warning('Matching chart requires complete 2-D sweep data.');
        return;
    end

    xf = linspace(x(1),x(end),1201);
    yf = linspace(y(1),y(end),1201);

    [XX,YY] = meshgrid(xf,yf);

    Fi = interp2(x,y,F,XX,YY,'linear');
    Si = interp2(x,y,S,XX,YY,'linear');

    thrustOK = Fi >= Fmin_kN - 1e-10;
    tsfcOK   = Si <= TSFCmax + 1e-12;

    allOK = thrustOK & tsfcOK;

    if any(allOK(:))

        feasibleS = Si;
        feasibleS(~allOK) = inf;

        [bestS,bestIdx] = min(feasibleS(:));

        xOpt = XX(bestIdx);
        yOpt = YY(bestIdx);

        % Refine along the thrust constraint boundary
        Fline = interp2(x,y,F, ...
            xOpt*ones(size(y)),y,'linear');

        delta = Fline - Fmin_kN;

        crossings = find( ...
            delta(1:end-1).*delta(2:end) <= 0);

        for m = crossings(:).'

            ya = y(m);
            yb = y(m+1);

            Fa = Fline(m);
            Fb = Fline(m+1);

            if abs(Fb-Fa) <= eps
                continue;
            end

            yc = ya + ...
                (Fmin_kN-Fa)*(yb-ya)/(Fb-Fa);

            Sc = interp2(x,y,S,xOpt,yc,'linear');

            if isfinite(Sc) && ...
                    Sc < bestS && Sc <= TSFCmax+1e-12

                yOpt = yc;
                bestS = Sc;
            end
        end

        Fopt = interp2(x,y,F,xOpt,yOpt,'linear');
        Sopt = interp2(x,y,S,xOpt,yOpt,'linear');

        if Fopt >= Fmin_kN-1e-8 && ...
                Sopt <= TSFCmax+1e-12

            qOpt = struct();
            qOpt.(names{1}) = xOpt;
            qOpt.(names{2}) = yOpt;

            rOpt = struct();
            rOpt.F = Fopt*1000;
            rOpt.TSFC = Sopt;

            for j = 1:3
                rOpt.(fields{j}) = interp2( ...
                    x,y,E(:,:,j),xOpt,yOpt,'linear');
            end

            optimum = struct( ...
                'input',qOpt, ...
                'result',rOpt);
        end
    end

    fprintf('\nENGINE MATCHING CHART:\n');
    fprintf('Minimum thrust = %.5f kN\n',Fmin_kN);
    fprintf('Maximum TSFC = %.9g kg/(N s)\n',TSFCmax);

    if ~isempty(optimum)

        fprintf('\nInterpolated minimum-TSFC design:\n');

        fprintf('%s = %.5f\n', ...
            names{1},optimum.input.(names{1}));

        fprintf('%s = %.5f\n', ...
            names{2},optimum.input.(names{2}));

        fprintf('Net thrust = %.5f kN\n', ...
            optimum.result.F/1000);

        fprintf('TSFC = %.9g kg/(N s)\n', ...
            optimum.result.TSFC);

        fprintf('Thermal efficiency = %.4f%%\n', ...
            optimum.result.etaThermal);

        fprintf('Propulsive efficiency = %.4f%%\n', ...
            optimum.result.etaPropulsive);

        fprintf('Overall efficiency = %.4f%%\n', ...
            optimum.result.etaOverall);

    else
        fprintf('No feasible interpolated design found.\n');
    end

    fig = figure( ...
        'Color','w', ...
        'Name','Engine performance matching chart', ...
        'NumberTitle','off', ...
        'Position',[100 90 1160 760]);

    ax = axes('Parent',fig, ...
        'Position',[0.09 0.12 0.86 0.83]);

    hold(ax,'on');
    grid(ax,'off');
    box(ax,'on');

    nfY = numel(yf);
    nfX = numel(xf);

    % Thrust constraint region (blue)
    rgbF = repmat( ...
        reshape([0.25 0.59 0.93],1,1,3),nfY,nfX,1);

    hShadeF = image(ax, ...
        'XData',[xf(1) xf(end)], ...
        'YData',[yf(1) yf(end)], ...
        'CData',rgbF);

    hShadeF.AlphaData = 0.20*double(thrustOK);
    hShadeF.HandleVisibility = 'off';

    % TSFC constraint region (orange)
    rgbS = repmat( ...
        reshape([1.00 0.65 0.29],1,1,3),nfY,nfX,1);

    hShadeS = image(ax, ...
        'XData',[xf(1) xf(end)], ...
        'YData',[yf(1) yf(end)], ...
        'CData',rgbS);

    hShadeS.AlphaData = 0.20*double(tsfcOK);
    hShadeS.HandleVisibility = 'off';

    % Common feasible region (green)
    rgbAll = repmat( ...
        reshape([0.12 0.68 0.36],1,1,3),nfY,nfX,1);

    hShadeAll = image(ax, ...
        'XData',[xf(1) xf(end)], ...
        'YData',[yf(1) yf(end)], ...
        'CData',rgbAll);

    hShadeAll.AlphaData = 0.66*double(allOK);
    hShadeAll.HandleVisibility = 'off';

    set(ax,'YDir','normal');

    [~,hF] = contour(ax,xf,yf,Fi, ...
        [Fmin_kN Fmin_kN], ...
        'Color',[0.02 0.33 0.73], ...
        'LineWidth',2.4);

    [~,hS] = contour(ax,xf,yf,Si, ...
        [TSFCmax TSFCmax], ...
        'Color',[0.82 0.33 0.05], ...
        'LineWidth',2.4, ...
        'LineStyle','--');

    feasible = ...
        (F >= Fmin_kN-1e-9) & ...
        (S <= TSFCmax+1e-12);

    [PX,PY] = meshgrid(x,y);

    hPts = gobjects(0);

    if any(feasible(:))
        hPts = scatter(ax, ...
            PX(feasible),PY(feasible),45, ...
            'MarkerFaceColor',[0.02 0.45 0.22], ...
            'MarkerEdgeColor','w', ...
            'LineWidth',0.7);
    end

    hBase = gobjects(0);

    if isfield(baseline,'input') && ...
            isfield(baseline.input,names{1}) && ...
            isfield(baseline.input,names{2})

        bx = baseline.input.(names{1});
        by = baseline.input.(names{2});

        if isscalar(bx) && isscalar(by)
            hBase = plot(ax,bx,by,'kx', ...
                'MarkerSize',13, ...
                'LineWidth',2.4, ...
                'LineStyle','none', ...
                'Clipping','off');
        end
    end

    hOpt = gobjects(0);

    if ~isempty(optimum)

        hOpt = plot(ax, ...
            optimum.input.(names{1}), ...
            optimum.input.(names{2}), ...
            'r*', ...
            'MarkerSize',15, ...
            'LineWidth',2, ...
            'LineStyle','none', ...
            'Clipping','off');
    end

    xlabel(ax,strrep(names{1},'_','\_'), ...
        'Interpreter','tex');

    ylabel(ax,strrep(names{2},'_','\_'), ...
        'Interpreter','tex');

    xlim(ax,[x(1) x(end)]);
    ylim(ax,[y(1) y(end)]);

    set(ax, ...
        'FontName','Times New Roman', ...
        'FontSize',16, ...
        'Layer','top');

    hSF = patch(ax,NaN,NaN, ...
        [0.25 0.59 0.93], ...
        'FaceAlpha',0.30, ...
        'EdgeColor','none');

    hSS = patch(ax,NaN,NaN, ...
        [1.00 0.65 0.29], ...
        'FaceAlpha',0.30, ...
        'EdgeColor','none');

    hSA = patch(ax,NaN,NaN, ...
        [0.12 0.68 0.36], ...
        'FaceAlpha',0.66, ...
        'EdgeColor','none');

    handles = [hF hS hSF hSS hSA];
    legendText = { ...
        sprintf('$F_{\\mathrm{baseline}} = %.3f\\ \\mathrm{kN}$',Fmin_kN), ...
        sprintf('$\\mathrm{TSFC}_{\\mathrm{baseline}} = %.5g$',TSFCmax), ...
        '$F \geq F_{\mathrm{baseline}}$', ...
        '$\mathrm{TSFC} \leq \mathrm{TSFC}_{\mathrm{baseline}}$', ...
        'Feasible region'};

    if ~isempty(hPts)
        handles = [handles hPts];
        legendText{end+1} = 'Feasible swept cases';
    end

    if ~isempty(hBase)
        handles = [handles hBase];
        legendText{end+1} = 'Baseline';
    end

    if ~isempty(hOpt)
        handles = [handles hOpt];
        legendText{end+1} = ...
            'Interpolated minimum TSFC';
    end

    lg = legend(ax,handles,legendText, ...
        'Location','northwest', ...
        'FontName','Times New Roman', ...
        'FontSize',12, ...
        'Box','off', ...
        'Interpreter','tex');

    lg.AutoUpdate = 'off';

end


function [Fmin_kN,TSFCmax]=matchingRequirements(baseline)
% Matching requirements equal the independently calculated baseline values.
    if isempty(baseline) || ~isfield(baseline,'result')
        error('A solved baseline case is required for matching constraints.');
    end
    Fmin_kN = baseline.result.F/1000;
    TSFCmax = baseline.result.TSFC;
end

function markSweepBaseline(ax,baseline,names,z,kind)
% Baseline marker and readable fixed-position annotation on each subplot.
    plotSweepMarker(ax,baseline,names,z,kind,'baseline');
end

function markSweepOptimum(ax,optimum,names,z,kind)
% Minimum feasible TSFC marker and annotation on each subplot.
    plotSweepMarker(ax,optimum,names,z,kind,'optimum');
end

function plotSweepMarker(ax,point,names,z,kind,role)
    q=point.input;
    if ~isfield(q,names{1}) || isempty(q.(names{1})), return; end
    bx=q.(names{1});
    hold(ax,'on');

    if strcmp(role,'baseline')
        caption='Baseline';
        vertical=.97;
    else
        caption='Min. feasible TSFC';
        vertical=.88;
    end

    if numel(names)>=2
        if ~isfield(q,names{2}) || isempty(q.(names{2})), return; end
        by=q.(names{2});
    else
        by=z;
    end

    % Consistent markers across thrust, TSFC and efficiency contours.
    % plot() instead of filled scatter() supports clear x and * symbols.
    if strcmp(role,'baseline')
        h=plot(ax,bx,by,'kx','LineStyle','none', ...
            'MarkerSize',13,'LineWidth',2.4,'Clipping','off');
    else
        h=plot(ax,bx,by,'r*','LineStyle','none', ...
            'MarkerSize',13,'LineWidth',2,'Clipping','off');
    end
    uistack(h,'top');

    switch kind
        case 'F'
            value=sprintf('%.2f kN',z/1000);
        case 'TSFC'
            value=sprintf('%.5f x10^{-5}',z*1e5);
        otherwise
            value=sprintf('%.2f%%',z);
    end
    % Normalized position prevents labels going off plot at pi_c = 40.
    text(ax,.03,vertical,sprintf('%s: %s',caption,value), ...
        'Units','normalized','HorizontalAlignment','left', ...
        'VerticalAlignment','top','FontName','Times New Roman', ...
        'FontSize',11,'FontWeight','bold','Color','k', ...
        'BackgroundColor','w','Margin',2,'Clipping','off');
end
