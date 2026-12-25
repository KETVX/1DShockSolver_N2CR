
N_BBtransition=load('Radiative transitions/N.txt');

rows=length(N_BBtransition);
N_BB=zeros(rows*5,3);

N_BB(1:rows,:)=N_BBtransition(:,1:3);
N_BB(rows+1:2*rows,:)=N_BBtransition(:,4:6);
N_BB(2*rows+1:3*rows,:)=N_BBtransition(:,7:9);
N_BB(3*rows+1:4*rows,:)=N_BBtransition(:,10:12);
N_BB(4*rows+1:5*rows,:)=N_BBtransition(:,13:15);
N_BB=N_BB(1:5*rows-3,:);
save('N_BB.dat','N_BB','-ascii');