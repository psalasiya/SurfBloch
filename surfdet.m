%----------------------------------------------------------------------------------------------------------------------%
function [cond, ky] = surfdet(n, s, nn)
%----------------------------------------------------------------------------------------------------------------------%

% solution of the surface (zero-traction) EVP: surface waves are propagating in the "horizontal" y-direction 
% output: condition number of the traction coefficient matrix Psis and the
% corresponding kys

%%% Inputs
% n  = index of the sampled ky
% s  = 1D vector of size 101 containing coordinates of cut-surface
% nn = 2D vector of size 101 x 2 with normal across the surface

%%% Outputs
% cond = condition number of the surface EVP 
% ky   = prescribed (sample) wavenumber ky

% Load variables from the Python postprocessing of the QEP generated data
file_n = "Matlab_data/";
filename = strcat(file_n, 'ky_', string(n-1), '.mat');
ld = load(filename);
ky    = ld.ky;    % ky
kappa = ld.kappa; % eigenvalues of the QEP for ky (N)
phi   = ld.phi;   % eigenfunctions of the QEP for ky (N)
G     = ld.G;     % shear modulus
x     = ld.x;     % global coordinate x
y     = ld.y;     % global coordinate y
d     = mean(s);  % mean depth of the surface

ny = size(y, 1);  % x is the depth direction (into the half-space)
hh  = y(ny, 1);   % period in the y-direction (tangent)

cn = zeros(ny, 1);
for i = 1 : ny
    % compute absolute difference of entire row to s(i)
    diffs = abs(x(i, :) - s(i));  
    % find column index of minimum difference
    [~, j] = min(diffs);  
    cn(i)  = j;
end

N = size(kappa, 2); % number of Block evanescent and propagating modes orthogonal to the cut surface

% index depth of the free surface cut
row_idx = (1:ny)';
nxcut   = sub2ind(size(x), row_idx, cn);  % x = cut*dd

% computing psi from phi
tau   = zeros(ny, N);  % QEP traction eigenfunctions
for n = 1 : N
    [dphindx, dphindy] = gradient(phi(:, :, n), abs(x(1,2)-x(1,1)), abs(y(2,1)-y(1,1)));
    phin = phi(:, :, n);
    
    dphinkdx = G(nxcut) .* (dphindx(nxcut) + 1i*kappa(n) * phin(nxcut));
    dphinkdy = G(nxcut) .* (dphindy(nxcut) + 1i*ky       * phin(nxcut));

    tau(:, n) = dphinkdx .* nn(:, 1) + dphinkdy .* nn(:, 2);
end

% Fourier components of taus (use 2-4x more than the minimum!)
yy = y(:, 1);  % vector of y-coordinates (the direction of Fourier expansion)
M = (N - mod(N,2)) / 2+2; % number of Fourier modes adapted (by parity) to N

psi = zeros(2*M+1, N);
for m = 1 : 2*M+1
  for n = 1 : N
    mm = m - (M+1);
    e = exp(-1i * (2*pi/hh) * mm * yy);
    psi(m,n) = (1/hh) * trapz(yy, tau(:, n) .* e);
  end
end

% compute the condition number of (Psis) 
[~, S, ~] = svd(psi);     % SVD of Psis
cond = S(1, 1) / S(N, N);  % condition number of Psis