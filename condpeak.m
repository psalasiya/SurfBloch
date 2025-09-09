%----------------------------------------------------------------------------------------------------------------------%
%-condpeak: computation of the surface vavenumber kystr
%----------------------------------------------------------------------------------------------------------------------%

% kystr is the peak location of the diagram c_{\boldsymbol{\psi}}(k_y), where k_y are the trial wavenumber values

% In the paper, depth of cut has the range dfrak\in[-0.5,0.5)
% In this code, depth of cut is given by cut=(dfrak+0.5)\in[0,1)

nky = 100; % total number of trial ky values

% Cut-surface coordinates
x = linspace(0, 1, 101)';
%%% straight cut (change the constant as per \dfrak)
s = 0 * ones(101, 1); 
%%% sinusoidal cut (change the constant as per \dfrak)
%s = 0.3 + 0.2 * sin(2*pi * x);

% Normal (DOUBLE CHECK!! when you change the coordinate system)
nn = zeros(101, 2);
for i = 1 : 101
    %%% orthogonal unit-cell with straight cut
    % nn(i, 2) = 0;
    % nn(i, 1) = -1;
    
    %%% orthogonal unit-cell with sinusoidal cut
    % mag = sqrt(1 + (0.2 * 2*pi * cos(2*pi * x(i)))^2);
    % nn(i, 2) =      0.2 * 2*pi * cos(2*pi * x(i)) / mag;
    % nn(i, 1) = -1 / mag;
    
    %%% oblique unit-cell (1:1) with straight cut
    % nn(i, 2) =  1/sqrt(2);
    % nn(i, 1) = -2/sqrt(2);
    
    %%% oblique unit-cell (1:2) with straight cut
    nn(i, 2) =  0.5/sqrt(5);
    nn(i, 1) = -2.5/sqrt(5);
end

%% load the Netgen solution and evaluate the surface EVP @each ky 
cond = zeros(nky, 1);  % condition number of the surface EVP at each ky
ky   = zeros(nky, 1);  % condition number of the surface EVP at each ky
nBC  = zeros(nky, 1);  % condition number of the surface EVP at each ky
for n = 1 : nky
  [cond(n), ky(n)] = surfdet(n, s, nn); 
end

%% surface EVP condition number: peak value and location 
[val, ind] = max(cond);
kystr = ky(ind);  % peak location of the condition number
plot(ky/pi, cond, 'o-')  % plot the variation of c_{\boldsymbol{\psi}} versus k_e
disp(['kyst/pi = ',num2str(kystr/pi)])  % shell output
