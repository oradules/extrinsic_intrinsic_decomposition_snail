%%%%%%%%%%%% Supplementary Figure 6 in Maillard et al, Mitotic reactivation and transcriptional bursting ...
clear all 
close all




for iii=1:4





    switch iii
        case 1
fname='snail_transgene/Sna_E3_07082021_2spots.xlsx';
        case 2
fname='snail_transgene/sna+INR_E2_04272021_2spots.xlsx';
        case 3
fname='snail_transgene/sna+INR_E3_04272021_2spots.xlsx';
      case 4
fname='snail_transgene/snaE1_04132021_2spots.xlsx';
    end


T = readtable(fname);

data=table2array(T(:,2:end));
time=table2array(T(:,1));


time=time*3.86; %%%% 3.86 s framelength


%%%%%%%%% paired
X= data(:,2:3:end);  %%% one allele
Y= data(:,1:3:end);  %%% another
D = data(:,3:3:end); %%% distance

%%%% symmetrize
X=[X,data(:,1:3:end)];
Y=[Y,data(:,2:3:end)];
D=[D,D];

tmin = 0*60;
%%%% select time
ind = find( time > tmin);
X = X(ind,:);
Y = Y(ind,:);
D = D(ind,:);
time = time(ind);




%%% filter
%windowSize=10; 
%X = conv2(X, ones(windowSize, 1) / windowSize, 'same');
%Y = conv2(Y, ones(windowSize, 1) / windowSize, 'same');


n=size(X);
mxdiffy = mean((X-Y).^2,2)/2;
mxy = mean(X.*Y,2);
mx  = mean(X,2);
my  = mean(Y,2);




tot  = mxdiffy;
cell = (mxy-mx.*my);




%%%% unpaired
XX=[];YY=[];
n=size(X);
npairs =3400;
[I, J] = find(triu(ones(n(2)), 1));  % returns all i ? j, i < j
pairs = [I, J];
perm = randperm(size(pairs, 1));
pairs_random = pairs(perm(1:npairs), :);
nn=size(pairs_random);
for ii=1:nn(1)
   i= pairs_random(ii,1);j= pairs_random(ii,2);
   x=X(:,i);y=Y(:,j);
   XX=[XX,x];YY=[YY,y]; 
end
mxdiffy = mean((XX-YY).^2,2)/2;
mxy = mean(XX.*YY,2);
mx  = mean(XX,2);
my  = mean(YY,2);



utot  = mxdiffy;
ucell = (mxy-mx.*my);





%%%%%%%%%%%% figure  displays instantaneous noise 
fsz=18;
sfsz=12;
h=figure(2)
subplot(2,1,1)
hold off
plot(time/60,(tot+cell)./(mx.*my),'g')
hold on 
plot(time/60,(utot+ucell)./(mx.*my),'gx')
plot(time/60,cell./(mx.*my),'r')
plot(time/60,ucell./(mx.*my),'b')
lgd=legend({'tot paired','tot unpaired','paired','unpaired'},'FontSize',sfsz);
lgd.Box = 'off';
%title('instantaneous')
set(gca,'fontsize',fsz)
subplot(2,1,2)
hold off
plot(time/60,cell./(tot+cell),'r')
hold on 
plot(time/60,ucell./(utot+ucell),'b')
lgd=legend({'paired/tot paired','unpaired/tot unpaired'},'FontSize',sfsz);
lgd.Box = 'off';
xlabel('Time [min]');
set(gca,'fontsize',fsz)




switch iii
    case 1
print(h,'-dpdf','Sna_E3_07082021_2spots.pdf')
    case 2
print(h,'-dpdf','sna+INR_E2_04272021_2spots.pdf')
    case 3
print(h,'-dpdf','sna+INR_E3_04272021_2spots.pdf')
    case 4
print(h,'-dpdf','snaE1_04132021_2spots.pdf')
end






end %%%% for III








