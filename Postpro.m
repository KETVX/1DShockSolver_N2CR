close all;

%-----------------------------------------------------------------%
%---------------------Number density 5 Species---------------------------%
%-----------------------------------------------------------------%
myColors = ["#0780cf"; "#f06464"; "#f7af59"; "#9489fa"; "#f0da49"; "#009db2"; 
            "#71c16f"; "#2aaaef"; "#5690dd"; "#bd88f5"; "#024b51"; "#765005"];
A1=myColors(1);
A2=myColors(2);
A3=myColors(3);
A4=myColors(4);

figure(1)
% plot(xlist,MolfSp(1,:),'-','LineWidth',1.5,'color',myColors(1));hold on;
% plot(xlist,MolfSp(2,:),'-','LineWidth',1.5,'color',myColors(2));hold on;
% plot(xlist,MolfSp(3,:),'-','LineWidth',1.5,'color',myColors(3));hold on;
% plot(xlist,MolfSp(4,:),'-','LineWidth',1.5,'color',myColors(4));hold on;
% plot(xlist,MolfSp(5,:),'-','LineWidth',1.5,'color',myColors(5));hold on;
% plot(xlist,Gas.NumSp(:,1),'-','LineWidth',1.5,'color',myColors(1));hold on;
% plot(xlist,Gas.NumSp(:,2),'-','LineWidth',1.5,'color',myColors(2));hold on;
plot(xlist,Gas.NumSp(:,3),'-','LineWidth',1.5,'color',myColors(3));hold on;
plot(xlist,Gas.NumSp(:,4),'-','LineWidth',1.5,'color',myColors(4));hold on;
plot(xlist,Gas.NumSp(:,5),'-','LineWidth',1.5,'color',myColors(5));hold on;


legend('N_{2}','N','N_{2}^+','N^{+}','e^{-}',...
    'Orientation','horizontal','location','west','Fontsize',15,'NumColumns',1)

legend('boxon');
set(gca, 'XScale', 'linear'); 
xlim([0,0.5]);
% ylim([1e-5,2]);
set(gca, 'YScale', 'linear');
xlabel('Time (s)'); 
ylabel('Molar fractions');  
set(gca,'Fontsize',15,'LineWidth',1.5,TickDir='in', ...
    TickLength=[.017 .01],XMinorTick='on',YMinorTick='on');%lable
box on;grid oFF;
x=70;
set (gcf,'Position',[650,600,x*9,x*6]);
legend('boxoff') 
print('-djpeg','Data/N2_N_compare','-r600');
%% 

%-----------------------------------------------------------------%
%------------------------------Tv---------------------------------%
%-----------------------------------------------------------------%
figure(2)
% plot(xlist,Ttr,'-','LineWidth',1.5,'color',A2);hold on;
% plot(xlist,Tv_avg,'--','LineWidth',1.5,'color',A2);hold on;
% plot(xlist,Tv_lsl,'--','LineWidth',1.5,'color',A2);hold on;
plot(xlist,Te,'--','LineWidth',1.5,'color',A1);hold on;
plot(xlist,Ttr,'--','LineWidth',1.5,'color',A1);hold on;

legend('T_{tr}','T_{v}','T_{e}',...
    'Orientation','horizontal','location','northeast','Fontsize',15,'NumColumns',1)
legend('boxon');
set(gca, 'XScale', 'log');
xlim([0,xlist(size(xlist,2))]);
%     ylim([0,15]);
xlabel('Time (s)'); 
ylabel('Temperature (K)');  
% ylim([1,6]);
set(gca,'Fontsize',15,'LineWidth',1.5,TickDir='in', ...
    TickLength=[.017 .01],XMinorTick='on',YMinorTick='on');%lable
box on;grid oFF;
x=70;
set (gcf,'Position',[650,600,x*9,x*6]);
legend('boxoff') 
print('-djpeg','Data/Th_Tv_Te_compare','-r600');

%% 

%-----------------------------------------------------------------%
%-------------Number density N2 electronic states ------------------%
%-----------------------------------------------------------------%
figure(3);

plot(xlist,Gas.Mof_N2elc(:,1),'-','LineWidth',1.5,'color',myColors(1));hold on;
plot(xlist,Gas.Mof_N2elc(:,2),'-','LineWidth',1.5,'color',myColors(2));hold on;
plot(xlist,Gas.Mof_N2elc(:,3),'-','LineWidth',1.5,'color',myColors(4));hold on;
plot(xlist,Gas.Mof_N2elc(:,4),'-','LineWidth',1.5,'color',myColors(5));hold on;
plot(xlist,Gas.Mof_N2elc(:,5),'-','LineWidth',1.5,'color',myColors(7));hold on;
% plot(xlist,Mol_N2elc(6,:)./Moltotal,'-','LineWidth',1.5,'color',myColors(8));hold on;
% plot(xlist,Mol_N2elc(7,:)./Moltotal,'-','LineWidth',1.5,'color',myColors(5));hold on;
% plot(xlist,Mol_N2elc(8,:)./Moltotal,'-','LineWidth',1.5,'color',myColors(7));hold on;
% plot(xlist,Mol_N2elc(9,:)./Moltotal,'-','LineWidth',1.5,'color',myColors(8));hold on;
plot(xlist,Gas.Mof_N2elc(:,10),'-','LineWidth',1.5,'color',myColors(5));hold on;
% plot(xlist,Mol_N2elc(11,:)./Moltotal,'-','LineWidth',1.5,'color',myColors(7));hold on;

legend('N_{2} (X)','N_{2} (A)','N_{2} (B)','N_{2} (W)','N_{2} (B'')','N_{2} (C)', ...
    'Orientation','horizontal','location','west','Fontsize',15,'NumColumns',1)

legend('boxon');
set(gca, 'XScale', 'log');
set(gca, 'YScale', 'log');
% xlim([1e-20,xlist(size(xlist,2))]);
ylim([1e-8,2]);
xlabel('x (m)'); 
ylabel('Molar fractions');  
set(gca,'Fontsize',15,'LineWidth',1.5,TickDir='in', ...
    TickLength=[.017 .01],XMinorTick='on',YMinorTick='on');%lable
box on;grid oFF;
x=70;
set (gcf,'Position',[650,600,x*9,x*6]);
legend('boxoff') 
print('-djpeg','Data/N2elc_compare','-r600');

%% 

%-----------------------------------------------------------------%
%-------------Number density N2p electronic states ------------------%
%-----------------------------------------------------------------%
figure(3);

plot(xlist,Gas.Mof_N2pelc(:,1),'-','LineWidth',1.5,'color',myColors(1));hold on;
plot(xlist,Gas.Mof_N2pelc(:,2),'-','LineWidth',1.5,'color',myColors(2));hold on;
plot(xlist,Gas.Mof_N2pelc(:,3),'-','LineWidth',1.5,'color',myColors(4));hold on;
plot(xlist,Gas.Mof_N2pelc(:,4),'-','LineWidth',1.5,'color',myColors(5));hold on;
plot(xlist,Gas.Mof_N2pelc(:,5),'-','LineWidth',1.5,'color',myColors(7));hold on;

legend('N_{2}^{+} (X)','N_{2}^{+} (A)','N_{2}^{+} (B)','N_{2}^{+} (W)','N_{2}^{+} (B'')','N_{2}^{+} (C)', ...
    'Orientation','horizontal','location','west','Fontsize',15,'NumColumns',1)

legend('boxon');
set(gca, 'XScale', 'log');
set(gca, 'YScale', 'log');
% xlim([1e-20,xlist(size(xlist,2))]);
ylim([1e-8,2]);
xlabel('x (m)'); 
ylabel('Molar fractions');  
set(gca,'Fontsize',15,'LineWidth',1.5,TickDir='in', ...
    TickLength=[.017 .01],XMinorTick='on',YMinorTick='on');%lable
box on;grid oFF;
x=70;
set (gcf,'Position',[650,600,x*9,x*6]);
legend('boxoff') 
print('-djpeg','Data/N2elc_compare','-r600');

%% 

%-----------------------------------------------------------------%
%----------------------N2 electronic temperature -----------------%
%-----------------------------------------------------------------%
figure(5)
plot(xlist,T_N2exclev(:,2:11)./Ttr,'-','LineWidth',1.5);hold on;
% plot(xlist.T_N2exclev(n1:n2,3)./HB1.Ttr(n1:n2),'-','LineWidth',1.5,'color',myColors(2));hold on;
% plot(xlist,HB1.T_N2exclev(n1:n2,4)./HB1.Ttr(n1:n2),'-','LineWidth',1.5,'color',myColors(3));hold on;
% plot(xlist,HB1.T_N2exclev(n1:n2,5)./HB1.Ttr(n1:n2),'-','LineWidth',1.5,'color',myColors(4));hold on;
% plot(xlist,HB1.T_N2exclev(n1:n2,6)./HB1.Ttr(n1:n2),'-','LineWidth',1.5,'color',myColors(5));hold on;
% plot(xlist,HB1.T_N2exclev(n1:n2,7)./HB1.Ttr(n1:n2),'-','LineWidth',1.5,'color',myColors(6));hold on;
% plot(xlist,HB1.T_N2exclev(n1:n2,8)./HB1.Ttr(n1:n2),'-','LineWidth',1.5,'color',myColors(7));hold on;
% plot(xlist,HB1.T_N2exclev(n1:n2,9)./HB1.Ttr(n1:n2),'-','LineWidth',1.5,'color',myColors(8));hold on;
% plot(xlist,HB1.T_N2exclev(n1:n2,10)./HB1.Ttr(n1:n2),'-','LineWidth',1.5,'color',myColors(12));hold on;
% plot(xlist,HB1.T_N2exclev(n1:n2,11)./HB1.Ttr(n1:n2),'-','LineWidth',1.5,'color',myColors(11));hold on;
plot(xlist,Te(:)./Ttr,'-s','LineWidth',1.5,'color','k','MarkerIndices',1:30:length(xlist));hold on;

legend('off');
set(gca, 'XScale', 'log')
% set(gca, 'YScale', 'log')
% xlim([xl,xr]);
% ylim([1,10]);
ylim([0,1]);

set(gca,'Fontsize',15,'LineWidth',1.5,TickDir='in', ...
    TickLength=[.017 .01],XMinorTick='on',YMinorTick='on');%lable
xlabel('Time (s)','Fontname','TIMES NEW ROMAN'); 
% ylabel('Temperature','Interpreter', 'latex','Fontname','TIMES NEW ROMAN','Fontsize',15);  
ylabel('$\frac{T_\mathrm{N_2,elc} }{T_\mathrm{tr}}$ ','Interpreter', 'latex','Fontname','TIMES NEW ROMAN','Fontsize',20);  
legend('$\mathrm{N_{2}}(A)$','$\mathrm{N_{2}}(B)$','$\mathrm{N_{2}}(W)$','$\mathrm{N_{2}}(B^{''})$', ...
       '$\mathrm{N_{2}}(a^{''})$','$\mathrm{N_{2}}(a)$','$\mathrm{N_{2}}(w)$','$\mathrm{N_{2}}(G)$',...
       '$\mathrm{N_{2}}(C)$','$\mathrm{N_{2}}(E)$','$e^{-}$',...
       'Interpreter', 'latex','Orientation','horizontal','location','northeast','Fontsize',12, ...
       'Fontname','TIMES NEW ROMAN','NumColumns',2)
box on;grid oFF;
% legend('boxon')
x=70;
set(gca, 'XScale', 'log');
set (gcf,'Position',[50,600,x*8,x*6]);
pos = get(gca, 'Position');
pos(1) = 0.13;  % 左边界从默认0.13增加到0.15
set(gca, 'Position', pos);
print('-djpeg','Number density','-r600');
%% 

%-----------------------------------------------------------------%
%----------------------N2p electronic temperature -----------------%
%-----------------------------------------------------------------%
figure(6)
plot(xlist,T_N2pexclev(:,2:5)./Ttr,'-','LineWidth',1.5);hold on;

legend('off');
set(gca, 'XScale', 'log')
% set(gca, 'YScale', 'log')
xlim([xl,xr]);
ylim([1,2.5]);

set(gca,'Fontsize',15,'LineWidth',1.5,TickDir='in', ...
    TickLength=[.017 .01],XMinorTick='on',YMinorTick='on');%lable
xlabel('Time (s)','Fontname','TIMES NEW ROMAN'); 
% ylabel('Temperature','Interpreter', 'latex','Fontname','TIMES NEW ROMAN','Fontsize',15);  
ylabel('$\frac{T_\mathrm{N_{2,elc}^+} }{T_\mathrm{tr}}$ ','Interpreter', 'latex','Fontname','TIMES NEW ROMAN','Fontsize',20);  
box on;grid oFF;
% legend('boxon')
x=70;
set (gcf,'Position',[50,600,x*8,x*6]);
pos = get(gca, 'Position');
pos(1) = 0.165;  % 左边界从默认0.13增加到0.15
set(gca, 'Position', pos);
print('-djpeg','Number density','-r600');
%% 

%-----------------------------------------------------------------%
%-------------  electronic state distribution   ------------------%
%-----------------------------------------------------------------%
figure(4);
k=400;
plot(vib_lad_N2(:,1)./NA./eVtoJ ,Num_N2vib(:,k)./vib_lad_N2(:,2) ,'o-','LineWidth',1.5,'color',myColors(6));hold on;
plot(elc_lad_N2(:,1)./NA./eVtoJ ,Num_N2elc(:,k)./elc_lad_N2(:,2) ,'o-','LineWidth',1.5,'color',myColors(1));hold on;
plot(elc_lad_N(:,1)./NA./eVtoJ  ,Num_Nelc(:,k)./elc_lad_N(:,2) ,'o-','LineWidth',1.5,'color',myColors(2));hold on;
plot(elc_lad_N2p(:,1)./NA./eVtoJ,Num_N2pelc(:,k)./elc_lad_N2p(:,2),'o-','LineWidth',1.5,'color',myColors(4));hold on;
plot(elc_lad_Np(:,1)./NA./eVtoJ ,Num_Npelc(:,k)./elc_lad_Np(:,2) ,'o-','LineWidth',1.5,'color',myColors(5));hold on;

legend('N_{2} vibration','N_{2}','N','N_{2}^{+}','N^{+}', ...
    'Orientation','horizontal','location','northeast','Fontsize',15,'NumColumns',1)

legend('boxon');
set(gca, 'YScale', 'log');
xlim([0,14.5]);
% ylim([1e-8,2]);
ylabel('Population/degeneracy'); 
% ylabel('Molar fractions');  
set(gca,'Fontsize',15,'LineWidth',1.5,TickDir='in', ...
    TickLength=[.017 .01],XMinorTick='on',YMinorTick='on');%lable
box on;grid oFF;
x=70;
set (gcf,'Position',[650,600,x*9,x*6]);
legend('boxoff') 
print('-djpeg','Data/elc_distribution','-r600');

