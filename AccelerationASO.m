% Acceleration of each atom in Atom Search Optimization (ASO).
% W. Zhao, L. Wang and Z. Zhang, "Atom search optimization and its application
% to solve a hydrogeologic parameter estimation problem", Knowledge-Based
% Systems, 163, 283-304, 2019.
%
% Inputs : Atom_Pop  - positions (Atom_Num x Dim)
%          Fitness   - objective value of each atom (minimisation)
%          Iteration, Max_Iteration - current and total iterations
%          X_Best    - best position found so far (1 x Dim)
%          alpha     - depth weight;  beta - multiplier weight
% Output : Acc       - acceleration (Atom_Num x Dim)
function Acc=AccelerationASO(Atom_Pop,Fitness,Iteration,Max_Iteration,Dim,Atom_Num,X_Best,alpha,beta)
  % Mass of each atom: a better (lower) fitness gives a larger mass.
  % Using max(Fitness) instead of min(Fitness) in the numerator only changes a
  % common factor, which cancels in the normalisation below.
  range=max(Fitness)-min(Fitness);
  if range==0
      range=1;   % FIX: all atoms equal -> equal masses (was 0/0 = NaN)
  end
  M=exp(-(Fitness-max(Fitness))./range);
  M=M./sum(M);

  G=exp(-20*Iteration/Max_Iteration);      % time-decay factor

  % Number of best neighbours: decreases from Atom_Num towards 2
  Kbest=floor(Atom_Num-(Atom_Num-2)*(Iteration/Max_Iteration)^0.5);
  [~,Index_M]=sort(M,'descend');

  % Centre of the Kbest atoms (same for every atom, so computed once)
  MK=sum(Atom_Pop(Index_M(1:Kbest),:),1)/Kbest;

  Acc=zeros(Atom_Num,Dim);
  for i=1:Atom_Num
      E=zeros(1,Dim);
      Distance=norm(Atom_Pop(i,:)-MK,2);   % length scale sigma(t)
      for ii=1:Kbest
          j=Index_M(ii);
          % Interaction force from neighbour j (Lennard-Jones based)
          Potential=LJPotentialASO(Atom_Pop(i,:),Atom_Pop(j,:),Iteration,Max_Iteration,Distance);
          Direction=(Atom_Pop(j,:)-Atom_Pop(i,:))/(norm(Atom_Pop(i,:)-Atom_Pop(j,:))+eps);
          E=E+rand(1,Dim)*Potential.*Direction;
      end
      % Total force = interaction force + attraction to the best position
      E=alpha*E+beta*(X_Best-Atom_Pop(i,:));
      Acc(i,:)=E./M(i)*G;                  % acceleration = force / mass
  end
end
