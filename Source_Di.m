function [Source_rec,Source_pro1,Source_pro2]=Source_Di(Ttr,Tv,Te,Tc,rate_Matrix, ...
                             E_rec,par_rec,Num_rec,h0_rec,...% reactants
                             E_pro,par_pro,Num_pro,h0_pro, ... ... % products 
                             Num_col,col1,col2)

    rates=Di_rates_allocation(Ttr,Tv,Te,Tc,rate_Matrix, ...
                             E_rec,par_rec,h0_rec,...% reactants
                             E_pro,par_pro,h0_pro, ... ... % products 
                             col1,col2);
    
    Source_rec=zeros(size(E_rec,1),1);
    length1=length(E_pro(:,1));
    Source_pro1=zeros(length1,1);
    length2=length(E_pro(:,2));
    Source_pro2=zeros(length2,1);

    for i=1:size(E_rec,1)

        if rates(i,1)==0
            continue;
        end

        stat1=rates(i,3);
        stat2=rates(i,4);
        change=(rates(i,2)*Num_pro(stat1,1)*Num_pro(stat2,2)-rates(i,1)*Num_rec(i))*Num_col;

%         if Num_rec(i)-abs(change)<0
% % %         if abs(change)>1e50
% 
%             change=change/abs(change)*Num_rec(i);
%         end

        Source_rec(i)=Source_rec(i)+change;
        Source_pro1(stat1)=Source_pro1(stat1)-change;
        Source_pro2(stat2)=Source_pro2(stat2)-change;

    end

end