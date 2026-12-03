function parametersproblem = PFCproblemparameters
% The problem specific ingredients of the Phase Field Crystal problem

% variable domain
parametersproblem.fixeddomain = false;
% fixed mean
parametersproblem.fixedmean = true; 

%nonquadratic part of the energy
parametersproblem.Enonlinearity = @(y,par) y.^4/4; 
% nonlinear part of the differential equation (derivative of previous one_
parametersproblem.nonlinearity = @(y,par) y.^3; 
% the order of the nonlinearity just defined
parametersproblem.ordernonlinearity = 3; 
% derivative of thios nonlinearity
parametersproblem.D1nonlinearity = @(y,par) 3*y.^2;
% the term by term absolute value of the second derivative of thenonlinearity
parametersproblem.abstermD2nonlinearity = @(y,par) 6*abs(y); 

% function where the "linear part" is defined 
parametersproblem.linear = @(y,par) PFCsymbol(y,par);

% function where the tail estimates are defined
parametersproblem.tailestimates = @(par,par2) PFCtailconstants(par,par2);

% parameter names
parametersproblem.parnames={'alpha'};

end

