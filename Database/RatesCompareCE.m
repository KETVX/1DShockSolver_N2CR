clear;clc;

NA=6.02214076e23;
h = 6.62607e-34;  % J/HZ
h0Sp=[0; 472680; 1509508; 1882128;  0]./NA; % T=298K, P=1atm, convert J/mol to J/particle ,
molwSp=[0.0280134; 0.0140067; 0.0280129; 0.0140062; 0.0005486e-3]; %kg/mol
eVtoJ=1.60217662e-19; % 1 eV 
cmntoJ=1.986e-23; % 1 cm-1
kb= 1.380649e-23; % J/K
massSp=molwSp./NA;

Ttotal=20000;
rate1=zeros(Ttotal,1);
rate2=zeros(Ttotal,1);
rate2=zeros(Ttotal,1);

for T=1:Ttotal
    rate1(T)=Arrhenius(2.02e11/6.02214e23*1e-6,0.81,13000,T);
    rate2(T)=Arrhenius(1.0e12/6.02214e23*1e-6,0.5,12200,T);
    rate3(T)=Arrhenius(2.4e-15*1e-6,1.0,0,T);
end

plot(rate1,'LineWidth',1.5);hold on;
plot(rate2,'LineWidth',1.5);hold on;
plot(rate3,'LineWidth',1.5);hold on;

set(gca,'Fontsize',15,'LineWidth',1.5,TickDir='in', ...
    TickLength=[.017 .01],XMinorTick='on',YMinorTick='on');%lable

xlabel('Temperature (K)','Fontname','TIMES NEW ROMAN','Fontsize',15); 
ylabel('Rates $\mathrm{(m^3/s)}$','Interpreter', 'latex','Fontname','TIMES NEW ROMAN','Fontsize',15);  

legend('Dunne et al.','Park et al.','Kossyi ei al.',...
       'Interpreter', 'latex','Orientation','horizontal','location','northoutside','Fontsize',15, ...
       'Fontname','TIMES NEW ROMAN','NumColumns',3)
legend('boxon')

% set(gca, 'XScale', 'log')
xlim([5e3,2e4]);
% ylim([-5e31,5e31]);
set(gca, 'YScale', 'log')
box on;grid oFF;
x=70;
set (gcf,'Position',[50,600,x*8.5,x*7]);
print('-djpeg','RateCompare','-r600');

function k=Arrhenius(A,alpha,B,T)
%         A=3.977e-16; alpha=0.280; B=85958; % 1 to 3
%         A=4.413e-14; alpha=-0.111; B=129395; % 1 to 10
        k=A.*power(T,alpha).*exp(-B./T);
end

