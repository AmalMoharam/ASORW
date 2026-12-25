% Hybrid Atom Search Optimization (ASO) and Random Walk (RW) 
%Paper"Enhancing Photovoltaic Efficiency: A Hybrid Atom Search Optimization with
%Random Walk Algorithm for Superior Parameter Estimation "
%Abstract: . Two hybrid algorithms that interleave ASO with 
%a biased/selective RW phase are proposed, operating at the Population or 
%Component level in a Sequential order, termed ASORW-PS and ASORW-CS. .
%
% Inputs : Particles_no - number of atoms;  Max_iter - number of iterations
%          lb, ub - bounds (number or row vector);  dim - dimension
%          fobj - objective, called as fobj(C',fun_name), one column per atom
% Outputs: Cbest_fit - best objective value;  Cbest - its position
%          Curve - best value at each iteration (for convergence plots)
% Evaluations used: Particles_no x Max_iter
function [Cbest_fit,Cbest,Curve]=ASORWPS(Particles_no,Max_iter,lb,ub,dim,fobj,fun_name,Run_no)
Cbest=zeros(1,dim);   Cbest_fit=inf; %best Atom
%ASO control parameters
 alphaASO=50;
 betaASO=0.2;
%Initialize the atoms' position randomly in the search space 
C=initialization(Particles_no,dim,ub,lb);
% Initialize the atoms' velocity randomly
Atom_V=initialization(Particles_no,dim,ub,lb);
Iter=0;
Curve=zeros(1,Max_iter); 

while Iter<Max_iter
%     disp(Iter)
   
      % Keep every atom inside [lb, ub]
      for i=1:size(C,1)  
        
        Flag4ub=C(i,:)>ub;
        Flag4lb=C(i,:)<lb;
        C(i,:)=(C(i,:).*(~(Flag4ub+Flag4lb)))+ub.*Flag4ub+lb.*Flag4lb;         
          
     
      end
        fitness=feval(fobj,C',fun_name); % Evaluate the fitness for each atom 
        
      for i=1:size(C,1)  
          
        if fitness(i)<Cbest_fit 
              Cbest_fit=fitness(i);  Cbest=C(i,:);
                                 
        end
      end
%       C
%       fitness
      % ASO acceleration from the current positions
      Atom_Acc=AccelerationASO(C,fitness,Iter,Max_iter,dim,Particles_no,Cbest,alphaASO,betaASO);
%---------------- Memory saving-------------------   
      % Greedy selection: keep the previous position if it was better
      if Iter==0
        fit_old=fitness;  C_old=C;
      end
    
     for i=1:Particles_no
         if fit_old(i)<fitness(i)
             fitness(i)=fit_old(i); C(i,:)=C_old(i,:);
         end
     end
             
    C_old=C;  fit_old=fitness;
%-------------------------------------------------
   % Population level: one operator per iteration, for all atoms.
   % Iter starts at 0, so: even Iter = random walk, odd Iter = ASO update.
    if rem(Iter,2)==1
       % ASO update of velocity and position
       Atom_V=rand(Particles_no,dim).*Atom_V+Atom_Acc;
       C=C+Atom_V;
    else
       % Random walk: difference of two randomly permuted populations,
       % scaled by one random number for all atoms and dimensions
       stepsize=rand*(C(randperm(Particles_no),:)-C(randperm(Particles_no),:));
       C=C+stepsize;
    end

    Curve(Iter+1)=Cbest_fit;
    Iter=Iter+1;  
       

end
