% Hybrid Atom Search Optimization (ASO) and Random Walk (RW) 
%Paper"Enhancing Photovoltaic Efficiency: A Hybrid Atom Search Optimization with
%Random Walk Algorithm for Superior Parameter Estimation "
%Abstract: . Two hybrid algorithms that interleave ASO with 
%a biased/selective RW phase are proposed, operating at the Population or 
%Component level in a Sequential order, termed ASORW-PS and ASORW-CS. .
%
% Requires cec20_func (official CEC2020 code with its input_data folder).
clear; clc;

Runs=1;               % number of independent runs
Particles_no=50;       % number of atoms (check: the manuscript states 100 for CEC2020)
FE_budget=1000000;     % CEC2020: D=5: 50,000; D=10: 1,000,000;
                       %          D=15: 3,000,000; D=20: 10,000,000
% Two evaluations per atom per iteration, so the iteration budget is halved
Max_FEs=FE_budget/2;
Max_iteration=fix(Max_FEs/Particles_no);
lb=-100;  ub=100;      % CEC2020 bounds
dim=10;                % dimension
func_num=1;            % benchmark function number
fobj=str2func('cec20_func');

Best=zeros(Runs,1);  Position=zeros(Runs,dim);  Curves=zeros(Runs,Max_iteration);
for run=1:Runs
    tic;
    [Best(run),Position(run,:),Curves(run,:)]=ASORWCS(Particles_no,Max_iteration,lb,ub,dim,fobj,func_num);
    fprintf('Run %d: best = %.6e (%.1f s)\n',run,Best(run),toc);
end
fprintf('Mean = %.6e  Std = %.6e  Best = %.6e\n',mean(Best),std(Best),min(Best));
save(sprintf('ASORWCS_f%d_D%d.mat',func_num,dim),'Best','Position','Curves');
