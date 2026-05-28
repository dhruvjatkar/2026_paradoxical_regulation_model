% AR Target Decoy model code; Written by Krishna Manoj Aravind
% Used in Paradoxical gene regulation explained by competition for genomic sites
clc; close all; clear all

%%
D_tot = 80;
T_tot = 15;
u_A = logspace(-2,2,50);
A_t = (0.005 + 2.5 * u_A.^4 ./ (u_A.^4 + 2^4))*100;
u_R = 10; %0 or 10
R_tot = (0.005 + 3.3 * u_R.^2 ./ (u_R.^2 + 14^2))*40; 

K_da = 50;
K_ta = 20000; %0MM 50; 1 MM 200; 3 MM 20000; 
K_tr = 15;
K_dr = 15;

kappa = 240;
beta = 30;
gamma = 3*log(2)/60;
%
Y_basal = T_tot*beta/gamma;
%
for index1 = 1:length(u_A)
    
A_tot = A_t(index1);
syms A R
sym_array = [A R];
sym = vpasolve([A*(1 + (D_tot/K_da/(1 + A/K_da + R/K_dr)) + (T_tot/K_ta/(1 + A/K_ta + R/K_tr))) == A_tot;...
                R*(1 + (D_tot/K_dr/(1 + A/K_da + R/K_dr)) + (T_tot/K_tr/(1 + A/K_ta + R/K_tr))) == R_tot],...
                sym_array);  %Overlapping binding sites 

% sym = vpasolve([A*(1 + (D_tot/K_da/(1 + A/K_da + R/K_dr))) == A_tot;...
%                 R*(1 + (D_tot/K_dr/(1 + A/K_da + R/K_dr)) + (T_tot/K_tr/(1 + R/K_tr))) == R_tot],...
%                 sym_array);         %K_ta -> \infty

% sym = vpasolve([A*(1 + (D_tot/K_da/(1 + A/K_da)) + (T_tot/K_ta/(1 + A/K_ta + R/K_tr))) == A_tot;...
%                 R*(1 + (D_tot/K_dr/(1 + R/K_dr)) + (T_tot/K_tr/(1 + A/K_ta + R/K_tr))) == R_tot],...
%                 sym_array);         %non-overlapping binding sites

 sym_cell = struct2cell(sym);
sol_eval = zeros(length(sym_cell{1}),length(sym_cell));
if(length(sym_cell) ~= length(sym_array)); error('bad boys'); end
for i = 1:length(sym_cell)
    sol_eval(:,i) = eval(sym_cell{i});
end
    
sol_final = 0*[1:length(sym_cell)] ;
for index2 = 1:length(sym_cell{1})  
    if isreal(sol_eval(index2,:)) && sum(sol_eval(index2,:)>=0)==length(sym_cell)
         sol_final = sol_eval(index2,:);
    end
end
A_m(index1) = sol_final(1);
R_m(index1) = sol_final(2);
% warning('off', 'symbolic:numeric:NumericalInstability')
            
T = T_tot/(1 + sol_final(1)/K_ta + sol_final(2)/K_tr); 
TA = T*sol_final(1)/K_ta; 

% D = D_tot/(1 + sol_final(1)/K_da + sol_final(2)/K_dr); 
% DA = D*sol_final(1)/K_da;  %for Figure 3

% T = T_tot/(1 + sol_final(2)/K_tr);          %K_ta -> \infty
% TA = 0;                                     %K_ta -> \infty

Y(index1) = (kappa*TA + beta*T)/gamma;
% Y(index1) = (kappa*DA + beta*D)/gamma; % For figure 3
end
loglog(u_A,Y/Y_basal)
