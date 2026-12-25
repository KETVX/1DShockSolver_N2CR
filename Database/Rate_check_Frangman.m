clear;clc

load('Database/N2_N2_VT_DR');
temperature=linspace(0,20000,200);
rate=zeros(200,1);
rate(:)=N2_N2_VT_DR(20,19,1:200)
plot(temperature,rate);
xlim([0,20000]);
ylim([1e-18,3e-10]);
set(gca, 'YScale', 'log')