cd ..
spark_d = [pwd '\SPARKLbL3.1.beta'];
cd(spark_d); 
k=2;
T_tr=Ttr(k); T_v=Te(k); T_e=Te(k);
Tv_EXC=Te(k);
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%% Write input.txt file %%%%%%%%%%%%%%%%%%%%%%%    
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%%%%%%%%%%%%%%%%%%%%%%%%%%% spectral parameters 
AF=10; nSp=5; min_wath=200; max_wath=2000; % nm
%constants=
N2 ='N2	  0.0280135	 1.900	15.58100	2';
N  ='N	  0.0140067	 1.650	14.53414	1';
N2p='N2+  0.0280129	 1.900	27.41900	1';
Np ='N+	  0.0140062	 1.650	29.60130	2';
e  ='e-	  5.4858e-07 0.007	0.000000	0';
NA=6.0221409e+23;

%number of particles per m^3
N2_pop_total =NumSp(1,k);
N_pop_total  =NumSp(2,k);
N2p_pop_total=NumSp(3,k);
Np_pop_total =NumSp(4,k);
e_pop_total =NumSp(5,k);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%% read the input.txt file   
%read lines
fid = fopen([spark_d '\INPUTS\Inputs.txt'],'r');
i = 1;
tline = fgetl(fid);
A{i} = tline;
while ischar(tline)
    i = i+1;
    tline = fgetl(fid);
    A{i} = tline;
end
fclose(fid);

% modify the settings

A{3} = [num2str(AF) '  Apparatus_Function'];
A{4} = [num2str(min_wath*10) '  Minimum_Wavelength']; % in Angstrom
A{5} = [num2str(max_wath*10) '  Maximum_Wavelength'];
A{6} = [num2str(nSp) '  Species'];

% modify gas properties 
A{10} = [num2str(T_tr) ' ' num2str(T_v) ' ' num2str(T_e) ' ' num2str(N2_pop_total) ' ' N2];
A{11} = [num2str(T_tr) ' ' num2str(T_v) ' ' num2str(T_e) ' ' num2str(N_pop_total) ' ' N];
A{12} = [num2str(T_tr) ' ' num2str(T_v) ' ' num2str(T_e) ' ' num2str(N2p_pop_total) ' ' N2p];
A{13} = [num2str(T_tr) ' ' num2str(T_v) ' ' num2str(T_e) ' ' num2str(Np_pop_total) ' ' Np];
A{14} = [num2str(T_tr) ' ' num2str(T_v) ' ' num2str(T_e) ' ' num2str(e_pop_total) ' ' e];

% write input file
cd([spark_d '\OUTPUTS']);
% Write cell A into txt
fid = fopen('Inputs.txt', 'w');
for i = 1:numel(A)
    if A{i+1} == -1
        fprintf(fid,'%s', A{i});
        break
    else
        fprintf(fid,'%s\n', A{i});
    end
end
fclose(fid);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%% Write N2-levels-Neq.txt file %%%%%%%%%%%%%%%%%%%%%%%    
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
cd(spark_d); cd ..;
A_N2=zeros(102,24);

elc_list=[1 2 3 4 5 6 7 8 10 11 14];
for i=1:size(elc_lad_N2,1)
    line=elc_list(i);
    if i==1
        A_N2(1,i)=Num_N2elc(i,k)./NumSp(1,k);
        A_N2(3:size(vib_lad_N2,1)+2,i)=Num_N2vib(:,k)./Num_N2elc(i,k);
    else
    vmax=elc_lad_N2(i,7); 
        % Write vibrational ditribution o each level 
        A_N2(1,line)=Num_N2elc(i,k)./NumSp(1,k);
%         Y=[elc_lad_N2(i,9:12)];
%         Ev=cal_Ev(Y,vmax);
%         par_vib=exp(-(Ev-Ev(1))./kb/Tv_EXC);
%         par_vib_total=sum(par_vib);
%         A_N2(3:vmax+2,line)=par_vib./par_vib_total;
        A_N2(3:vmax+2,line)=Boltzmann_allocation2(T_tr,T_v,Tv_EXC,0,elc_lad_N2(i,:),'M_EXC_vib');

    end
end

cd([spark_d '\INPUTS']);
save('N2-levels-Neq.txt','A_N2','-ascii');

fid = fopen([spark_d '\INPUTS\N2-levels-Neq.txt'],'r');
i = 1;
tline = fgetl(fid);
A{i} = tline;
while ischar(tline)
    i = i+1;
    tline = fgetl(fid);
    A{i} = tline;
end
fclose(fid);
A{2}=[];
fid = fopen('N2-levels-Neq.txt', 'w');
for i = 1:numel(A)
    if A{i+1} == -1
        fprintf(fid,'%s', A{i});
        break
    else
        fprintf(fid,'%s\n', A{i});
    end
end
fclose(fid);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%% Write N2II-levels-Neq.txt file %%%%%%%%%%%%%%%%%%%%%%%    
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
cd(spark_d); cd ..;
A_N2p=zeros(102,size(elc_lad_N2p,1)-1);


line=0;
for i=1:size(elc_lad_N2p,1)
%     if i==4
%         continue;
%     end
    vmax=elc_lad_N2p(i,7); 
%     Y=[elc_lad_N2p(i,9:12)];
%     Ev=cal_Ev(Y,vmax);
%     par_vib=exp(-(Ev-Ev(1))./kb/Tv_EXC);
%     
%     par_vib_total=sum(par_vib);
    line=line+1;
    A_N2p(1,line)=Num_N2pelc(i,k)./NumSp(3,k);
%     A_N2p(3:vmax+2,line)=par_vib./par_vib_total;
    A_N2p(3:vmax+2,line)=Boltzmann_allocation2(T_tr,T_v,Tv_EXC,0,elc_lad_N2p(i,:),'M_EXC_vib');
end

cd([spark_d '\INPUTS']);
save('N2II-levels-Neq.txt','A_N2p','-ascii');

fid = fopen([spark_d '\INPUTS\N2II-levels-Neq.txt'],'r');
i = 1;
tline = fgetl(fid);
A{i} = tline;
while ischar(tline)
    i = i+1;
    tline = fgetl(fid);
    A{i} = tline;
end
fclose(fid);
A{2}=[];
fid = fopen('N2II-levels-Neq.txt', 'w');
for i = 1:numel(A)
    if A{i+1} == -1
        fprintf(fid,'%s', A{i});
        break
    else
        fprintf(fid,'%s\n', A{i});
    end
end
fclose(fid);

%%%%%%%%%%%%%%%%%%%%%%%%%% copy file %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

cd([spark_d '\OUTPUTS']);
filename = 'Inputs.txt';
copyfile(filename, [spark_d '\INPUTS\Inputs.txt']);

%%%%%%%%%%%%%%%%%%%%%%%%%% Run spark %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
cd ..
SPARKLbL_noGUI;
cd([pwd '\OUTPUTS']);

%%%%%%%%%%%%%%%%%%%%%%%%%% extract %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
gunzip('nu_IE_IA_Total.txt.gz');

%%%%%%%%%%%%%%%%%%%%%%%%%% plot %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
output=importdata('nu_IE_IA_Total.txt'); 

d_tube=0.15; s=0; ds=1e-5;

I_v=output(:,2)./output(:,3).*(1-exp(-output(:,3)*d_tube));
wavelength=1./output(:,1)*1e7; % nm
newIv=I_v.*1e-4./power(wavelength,2)*1e7*1e3; % W/(cm-2*μm*sr)

figure(1);
plot(wavelength,newIv,LineWidth=1.5);hold on       % Spectral intensity
% plot(wavelength,output(:,3));hold on % Absorption coefficient
% plot(wavelength,output(:,2));% Emission coefficient
% plot(output(:,1),output(:,2));         % Emission coefficient

xlim([200,500]);
xlabel('Wavelength (nm)');  ylabel('Radiance (W/cm^{2}/μm/sr)'); 
% led=legend('0 mm','100 mm','200 mm','358 mm');
% set(led,'EdgeColor','none')
set(gca,'Fontsize',15,'LineWidth',1.5,TickDir='in', ...
    TickLength=[.017 .01],XMinorTick='off',YMinorTick='off');
% grid on;

print('-djpeg','radiance','-r600');
x=70;
set (gcf,'Position',[50,600,x*9,x*6]);