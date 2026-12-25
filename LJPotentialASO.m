% Lennard-Jones based interaction term of ASO (Zhao et al., 2019).
% Inputs : Atom1, Atom2 - positions of the two atoms
%          Iteration, Max_Iteration
%          s - length scale (distance of Atom1 from the centre of the Kbest atoms)
% Output : Potential - scalar weight of the force between the atoms
%          (positive or negative: repulsion or attraction)
function Potential=LJPotentialASO(Atom1,Atom2,Iteration,Max_Iteration,s)
  r=norm(Atom1-Atom2,2);
  c=(1-(Iteration-1)/Max_Iteration).^3;              % depth decay
  rsmin=1.1+0.1*sin(Iteration/Max_Iteration*pi/2);   % lower limit of r/s
  rsmax=1.24;                                        % upper limit of r/s

  % FIX: max(s,eps) avoids 0/0 = NaN when the atom lies on the centre.
  % Then limit r/s to [rsmin, rsmax].
  rs=min(max(r/max(s,eps),rsmin),rsmax);

  Potential=c*(12*(-rs)^(-13)-6*(-rs)^(-7));
end
