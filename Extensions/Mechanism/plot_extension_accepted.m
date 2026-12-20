function report=plot_extension_accepted(resultsRoot,auditRoot,outputRoot)
                                                                               
here=fileparts(mfilename('fullpath'));addpath(fullfile(here,'Library'));
assert(~isfolder(outputRoot));mkdir(outputRoot);
r=jsondecode(fileread(fullfile(resultsRoot,'run_report.json')));
a=jsondecode(fileread(fullfile(auditRoot,'report.json')));assert(r.Pass&&a.Pass);
assert(strcmp(a.RunReportSHA256,file_sha256(fullfile(resultsRoot,'run_report.json'))));
T=readtable(fullfile(auditRoot,'independent_envelopes.csv'),TextType='string');
C=readtable(fullfile(auditRoot,'category_summary.csv'),TextType='string');
categories=["both_necessary","single_sufficient","still_infeasible","baseline_feasible"];
codes=["B","S","I","F"];pairs=strings(0,1);labels=strings(0,1);categoryIndex=[];
for k=1:4
 ids=sort(unique(T.PairID(T.Category==categories(k))));
 for j=1:numel(ids)
  row=find(T.PairID==ids(j),1);pairs(end+1,1)=ids(j);            
  labels(end+1,1)=codes(k)+" "+erase(T.Family(row),"S2F")+" "+T.Topology(row);            
  categoryIndex(end+1,1)=k;            
 end
end
n=numel(pairs);assert(n==r.Pairs);col=[.10 .34 .65;.10 .54 .38];markers={'o','s'};
f=figure('Visible','off','Color','white','Units','centimeters','Position',[2 2 17 23.5],...
 'PaperUnits','centimeters','PaperPosition',[0 0 17 23.5],'PaperSize',[17 23.5],'Renderer','painters');
cleanup=onCleanup(@()close(f));
ax1=axes(f,'Position',[.185 .415 .335 .49]);hold(ax1,'on');
ax2=axes(f,'Position',[.625 .415 .335 .49]);hold(ax2,'on');
checkNames=["CentralPlate","CoverPlates"];capacity=zeros(n,2);demand=capacity;first=capacity;reverse=capacity;
for j=1:2
 for i=1:n
  row=find(T.PairID==pairs(i)&T.Check==checkNames(j));assert(isscalar(row));
  capacity(i,j)=T.SymmetricCapacity(row);demand(i,j)=T.SymmetricDemand(row);
  assert(T.CapacityFirst(row)~=0&&T.CapacitySecond(row)~=0,'Zero capacity denominator requires explicit plotting treatment');
  first(i,j)=abs(T.DemandSecond(row))/abs(T.CapacityFirst(row));
  reverse(i,j)=abs(T.DemandFirst(row))/abs(T.CapacitySecond(row));
 end
 y=(1:n)'+(j-1.5)*.16;
 line(ax1,capacity(:,j),y,'LineStyle','none','Marker',markers{j},'Color',col(j,:),'MarkerSize',4.5,'MarkerFaceColor','white');
 line(ax2,demand(:,j),y,'LineStyle','none','Marker',markers{j},'Color',col(j,:),'MarkerSize',4.5,'MarkerFaceColor','white');
end
for ax=[ax1 ax2]
 set(ax,'YDir','reverse','YLim',[.4 n+.6],'YTick',1:n,'Box','off');
 for k=find(diff(categoryIndex))',yline(ax,k+.5,':','Color',[.72 .72 .72]);end
 xline(ax,0,':','Color',[.55 .55 .55]);
end
set(ax1,'YTickLabel',labels,'TickLabelInterpreter','none');set(ax2,'YTickLabel',[]);
title(ax1,'(a) Capacity contribution','FontWeight','normal');title(ax2,'(b) End-force contribution','FontWeight','normal');
xlabel(ax1,'Symmetric \Delta r_C');xlabel(ax2,'Symmetric \Delta r_F');
padX(ax1);padX(ax2);ax2.XAxis.Exponent=0;
lg=legend(ax1,{'Central plate','Cover plates'},'Location','none','Box','off','FontSize',10,'Orientation','horizontal');
lg.Position=[.28 .925 .47 .025];ax1.Position=[.185 .415 .335 .49];
ax3=axes(f,'Position',[.185 .15 .335 .19]);hold(ax3,'on');
assert(all(first(:)>0)&&all(reverse(:)>0),'Zero demand needs explicit nonlog display');
lim=[min([first(:);reverse(:)])*.55 max([first(:);reverse(:)])*1.8];
line(ax3,lim,lim,'Color',[.5 .5 .5],'LineStyle',':');
for j=1:2,line(ax3,first(:,j),reverse(:,j),'LineStyle','none','Marker',markers{j},'Color',col(j,:),'MarkerSize',4.5,'MarkerFaceColor','white');end
set(ax3,'XScale','log','YScale','log','XLim',lim,'YLim',lim,'Box','off');
title(ax3,'(c) Order comparison','FontWeight','normal');xlabel(ax3,'|\Delta r_F| / |\Delta r_C|, C first');ylabel(ax3,'|\Delta r_F| / |\Delta r_C|, F first');
ax4=axes(f,'Position',[.655 .15 .305 .19]);hold(ax4,'on');counts=zeros(4,2);den=zeros(4,1);
for k=1:4
 for j=1:2,row=find(C.Category==categories(k)&C.Check==checkNames(j));assert(isscalar(row));counts(k,j)=C.ControllerSwitchPairs(row);den(k)=C.SelectedPairs(row);end
end
b=bar(ax4,1:4,counts,'grouped');for j=1:2,b(j).FaceColor=col(j,:);b(j).EdgeColor='none';end
ylim(ax4,[0 max(1,max(counts,[],'all'))*1.5]);set(ax4,'XTick',1:4,'XTickLabel',codes+" ("+string(den')+")",'Box','off');ylabel(ax4,'Changed envelopes (count)');
title(ax4,'(d) Envelope controllers','FontWeight','normal');
for j=1:2,for k=1:4,text(ax4,b(j).XEndPoints(k),counts(k,j)+.15,sprintf('%d',counts(k,j)),'HorizontalAlignment','center','FontSize',10);end,end
annotation(f,'textbox',[.02 .015 .96 .05],'String',{'B: both upgrades necessary   S: one upgrade sufficient','I: all packages infeasible   F: baseline feasible'},'EdgeColor','none','HorizontalAlignment','center','FontSize',10,'FontName','Times New Roman');
annotation(f,'textbox',[.02 .94 .96 .04],'String',sprintf('%d fixed pairs from %d families, prescribed rotational law',r.Pairs,r.Families),'EdgeColor','none','HorizontalAlignment','center','FontSize',11,'FontName','Times New Roman');
objects=findall(f,'-property','FontName');set(objects,'FontName','Times New Roman');
objects=findall(f,'-property','FontSize');set(objects,'FontSize',10);
assert(isempty(findall(f,'Type','image'))&&isempty(findall(f,'Type','surface')));
stem=fullfile(outputRoot,'Mechanism_Coverage');savefig(f,[stem '.fig']);
print(f,[stem '.svg'],'-dsvg','-painters');print(f,[stem '.pdf'],'-dpdf','-painters');print(f,[stem '.png'],'-dpng','-r300');
                                                                              
originalSHA=file_sha256([stem '.fig']);scratch=fullfile(outputRoot,'Editability_Scratch.fig');copyfile([stem '.fig'],scratch);
g=openfig(scratch,'invisible');texts=findall(g,'Type','text');ix=find(arrayfun(@(x)ischar(x.String)&&~isempty(x.String),texts),1);assert(~isempty(ix));
texts(ix).String='Editable text persistence check';ln=findall(g,'Type','line');ix=find(arrayfun(@(x)numel(x.YData)>1,ln),1);assert(~isempty(ix));
ln(ix).Tag='GeometryPersistenceCheck';oldY=ln(ix).YData;ln(ix).YData=oldY+.001;savefig(g,scratch);close(g);
g=openfig(scratch,'invisible');assert(any(arrayfun(@(x)ischar(x.String)&&strcmp(x.String,'Editable text persistence check'),findall(g,'Type','text'))));
edited=findall(g,'Tag','GeometryPersistenceCheck');assert(isequal(edited.YData,oldY+.001));close(g);assert(strcmp(originalSHA,file_sha256([stem '.fig'])));
plotData=table(repelem(pairs,2),repmat(checkNames',n,1),reshape(capacity',[],1),reshape(demand',[],1),reshape(first',[],1),reshape(reverse',[],1),...
 'VariableNames',{'PairID','Check','SymmetricCapacity','SymmetricDemand','DemandCapacityRatioCapacityFirst','DemandCapacityRatioDemandFirst'});
writetable(plotData,fullfile(outputRoot,'plot_data.csv'));writetable(C,fullfile(outputRoot,'controller_data.csv'));
report=struct('Pass',true,'PlotSourceSHA256',file_sha256([mfilename('fullpath') '.m']),'ScientificAuditSHA256',file_sha256(fullfile(auditRoot,'report.json')),...
 'RunReportSHA256',file_sha256(fullfile(resultsRoot,'run_report.json')),'Canvas_mm',[170 235],'MinimumFont_pt',10,'Pairs',n,'Families',r.Families,...
 'NativeFigureEditableRoundTrip',true,'OriginalFIGUnchanged',true,'VectorObjectCheck',true,'ActualVisualReview',false,'PDFEmbeddedFontClaim',false);
fid=fopen(fullfile(outputRoot,'run_report.json'),'w');fprintf(fid,'%s',jsonencode(report,PrettyPrint=true));fclose(fid);
end
function padX(ax)
x=xlim(ax);d=diff(x);xlim(ax,x+[-1 1]*max(d,.00000001)*.1);
end
