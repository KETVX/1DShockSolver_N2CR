clear; clc;
Y=[7.3e-2      2.00e0;
   2.36e3     -1.73e-2;
  -1.43e1     -3.01e-5;
  -3.31e-3    -6.93e-8;
  -1.95e-4          0]; 

% Y=[-1.89e-1    1.45e0;
%     1.46e3    -1.75e-2;
%    -1.40e1    -1.40e-4;
%     2.40e-2          0;
%     2.56e-3          0]; 

% Y=[1460.941    1.45e0;
%     -13.980    -1.75e-2;
%      2.4e-2    -1.40e-4;
%    -2.56e-3          0;
%         0          0]; 

% Y=[ -1.20e-1   1.93e0;
%      2.21e3   -1.88e-2;
%     -1.62e1  -6.77e-5;
%      4.00e-3  -2.32e-6;
%     -6.10e-3   0;
%      3.90e-4   0;
%     -1.40e-5   0;
%      2.00e-7   0]; 


TvJ=0; v=0; Jr=1; Te=0;
TvJ=zeros(55,1);
cmntoJ=1.986e-23; % 1 cm-1
eVtoJ=1.60217662e-19; % 1 eV

for v=1:length(TvJ)
    for i=1:length(Y)
        TvJ(v)=TvJ(v)+Y(i,1)*power(v-1+0.5,i-1)*power(Jr*(Jr+1),0);
    end
    
%     for i=1:length(Y)
%         TvJ(v)=TvJ(v)+Y(i,2)*power(v-1+0.5,i-1)*power(Jr*(Jr+1),1);
%     end
end
TvJ=TvJ+Te;
TvJ=TvJ*cmntoJ/eVtoJ;
% plot(TvJ);hold on;

% gamma=Y(3,2); delta=Y(4,2); ksi=0;
% r=linspace(1.5,3,100); re=1.09768; De=79886.67;
% VHH=zeros(100,1);
% for i=1:100
%     VHH(i)=De* (power(1-exp(-gamma*(r(i)-re)),2) + ...
%         delta*power(gamma*(r(i)-re),3)*exp(-2*gamma*(r(i)-re))*(1+ksi*gamma*(r(i)-re)) );
% end
% plot(r,VHH);



