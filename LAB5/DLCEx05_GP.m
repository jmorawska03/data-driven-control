% ---------------------------------------------------------------------
%
% DLC exercise on learning functions with Gaussian process regression
%
% ---------------------------------------------------------------------

function DLCEx06_GP_Sol (varargin)
  f = @(x) sin (x) + cos (1.5*x);
  xs = (-10:0.1:10)';
  n = 50;

  if nargin > 0
    xs = varargin{1};
    if nargin > 1
      n = varargin{2};
      if nargin > 2
        warning ('only 2 arguments expected, ignoring the rest');
      end
    end
  end
  sigma_w = 0.1;

  % Gaussian process regression
  % -------------------------------------------------------------------

  rng (1,'twister');
  x = rand(n,1) * 20 - 10;
  y = f(x) + sigma_w * randn (n,1);

  % Hyperparameter optimization
  f_hyper = @(theta) y'/(Km(x,x,theta(1),theta(2))+sigma_w^2*eye(n))*y + ...
                     log(det(Km(x,x,theta(1),theta(2))+sigma_w^2*eye(n)));
  theta_opt = fmincon(f_hyper,[1;1],[],[],[],[],[0;0],Inf(2,1));
  theta = [1 1; 1 0.5; 1 3; 10 1; theta_opt'];

  for ii = 1:5
    sig_eta2 = theta(ii,1);
    l = theta(ii,2);
    % Compute the posterior distribution
    K_x_x   = Km (x, x, sig_eta2, l) + sigma_w^2*eye(n);
    K_xs_x  = Km (xs, x, sig_eta2, l);
    K_xs_xs = Km (xs, xs, sig_eta2, l);
    m = K_xs_x / K_x_x * y;
    K = K_xs_xs - K_xs_x / K_x_x * K_xs_x';
    % Compute standard deviations of posterior predictions for drawing a two
    % standard deviation bound around the mean
    sigma_s = sqrt (diag(K));
    N = 3;
    ys = mvnrnd(m,K,N);
    
    figure (ii)
    clf ();
    hold on;
    leg = {'\pm 2\sigma range of prediction' 'True function values' 'Mean prediction' 'Measured values' 'Samples of posterior prediction'};
    fill ([xs ; flip(xs)], [m + 2*sigma_s ; flip(m - 2*sigma_s)], [0.96,0.98,1.00]);
    plot (xs, f (xs),'-.','color',[0.8,0.5,0.0],'linewidth',2);
    plot (xs,m,'-.','color',[0.4,0.6,0.8],'linewidth',2);
    plot (x, y, 'ok','markersize',8,'linewidth',2);
    for i = 1:N
      plot (xs,ys(i,:),'-.','color',[0.50+i/8/N,0.50+i/4/N,0.9-i/4/N],'linewidth',1);
    end
    grid on;
    xlabel ('x');
    ylabel ('y');
    ylim ([-3, 3]);
    legend (leg);
    legend ('location','southeast');
  end
           
end

% ---------------------------------------------------------------------
%
% function for the covarince matrix
%
%   Km (x1, x2, sig_eta2, l)
%
%   x1, x2:  Inputs to the covarince matrix
%   sig_eta2:    Scaling parameter of the squared exponential kernel
%   l:       Characteristic length-scale of the squared exponential kernel
% ---------------------------------------------------------------------

function Kx = Km (x1, x2, sig_eta2, l)
  n1 = length (x1);
  n2 = length (x2);
  Kx = zeros (n1,n2);
  for i = 1:n1
    for j = 1:n2
      Kx(i,j) = k (x1(i), x2(j), sig_eta2, l);
    end
  end
end

% ---------------------------------------------------------------------
%
% function for the squared exponential kernel
%
%   k (x1, x2, sig_eta2, l)
%
%   x1, x2:  Inputs to the kernel
%   sig_eta2:    Scaling parameter
%   l:       Characteristic length-scale
% ---------------------------------------------------------------------

function kx = k (x1, x2, sig_eta2, l)
  kx = sig_eta2 * exp (-(x1-x2)^2/2/l^2);
end
