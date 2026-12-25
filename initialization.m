% Random initial population inside the bounds.
% Adapted from the Grey Wolf Optimizer source code by Seyedali Mirjalili
% (S. Mirjalili, S. M. Mirjalili, A. Lewis, "Grey Wolf Optimizer",
% Advances in Engineering Software, 69, 46-61, 2014).
%
% ub, lb : one number for all variables, or one value per variable
%          (row or column vector)
function Positions=initialization(SearchAgents_no,dim,ub,lb)
  if numel(ub)==1          % same bounds for all variables
      Positions=rand(SearchAgents_no,dim).*(ub-lb)+lb;
  else                     % different bounds for each variable
      Positions=zeros(SearchAgents_no,dim);
      for i=1:dim
          Positions(:,i)=rand(SearchAgents_no,1).*(ub(i)-lb(i))+lb(i);
      end
  end
end
