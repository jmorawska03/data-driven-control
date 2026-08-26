% ---------------------------------------------------------------------
%
% DLC exercise on using reinforcement learning for control
%
% ---------------------------------------------------------------------

function DLCEx05_RL_Sol (varargin)
  if exist ('OCTAVE_HOME','builtin') == 5
    pkg load control;
  end
  rng (4,'twister');

  Phi   = 0.1;
  sigma = sqrt (2*pi*Phi);
  [sysd,A,B,~,~,n,m] = batch_system ();
  Q = eye (n,n);
  R = eye (m,m);

  if nargin > 0
    Q = varargin{1};
    if nargin > 1
      R = varargin{2};
      if nargin > 2
        warning ('only 2 arguments Q and R expected, ignoring the rest');
      end
    end
  end

  Q_bar = blkdiag (Q,R);
  N_on = (n+m)*(n+m+1)/2 + 1;
  N_off = (n+1)*m+n;

  % Collect data for initial stabilizing K and the off-policy method 
  % -------------------------------------------------------------------

  ut = sigma*randn (N_off,m);
  [~, ~, xt] = lsim (sysd, ut);
  Z = [xt(1:n+m,:)';ut(1:n+m,:)'];

  if rank(Z) < n+m
    error ('Z is singular');
  end
  ZQZ = Z'*Q_bar*Z;

  % Initial stabilizing K by data-driven dead-beat design
  K = dead_beat (ut, xt);
  max_lambda = max (abs (eig (A - B*K)));
  if max_lambda > 0.01
    error ('dead-beat design failed, max. abs. eigenvalue is %d\n', max_lambda);
  end

  % Policy iteration algorithm
  % -------------------------------------------------------------------

  tic
  K_pi = K;
  K_diff = 1;
  while (K_diff > 1e-6)
    P = dlyap((A-B*K_pi)',Q+K_pi'*R*K_pi);
    K_new = (R+B'*P*B)\B'*P*A;
    K_diff = norm (K_new - K_pi);
    K_pi = K_new;
  end
  t_pi = toc;

  % On-policy Q-learning algorithm
  % -------------------------------------------------------------------

  tic
  K_on = K;
  K_diff = 1;
  while (K_diff > 1e-6)
    A_cl = A - B*K_on;
    B_cl = B;
    C_cl = -K_on;
    D_cl = eye(m,m);
    sysd_cl = ss (A_cl,B_cl,C_cl,D_cl,sysd.ts);
    e = sigma*randn (N_on,m);
    [ut_on, ~, xt_on] = lsim (sysd_cl, e);
             
    % Solve the Bellman equation
    theta = bellman (xt_on, ut_on, Q_bar, K_on);
    theta_uu = theta (n+1:end,n+1:end);
    theta_ux = theta (n+1:end,1:n);
    K_new = theta_uu\theta_ux;
    K_diff = norm (K_new - K_on);
    K_on = K_new;
  end
  t_on = toc;

  % Off-policy Q-learning algorithm
  % -------------------------------------------------------------------
  
  tic
  K_off = K;
  K_diff = 1;
  while (K_diff > 1e-6)
    Yi = [xt(2:n+m+1,:)';-K_off*xt(2:n+m+1,:)'];
    theta = dlyap(Yi',ZQZ,[],Z');
    theta_uu = theta (n+1:end,n+1:end);
    theta_ux = theta (n+1:end,1:n);
    K_new = theta_uu\theta_ux;
    K_diff = norm (K_new - K_off);
    K_off = K_new;
  end
  t_off = toc;
  
  % Display results
  % -------------------------------------------------------------------
  
  tic
  K_lqr = lqr (sysd, Q, R)
  t_lqr = toc
  K_pi
  t_pi
  K_on
  t_on
  K_off
  t_off
end

% ----------------------------------------------------------------------
% Solve the Bellman equation for the on-policy Q-learning algorithm
%
%   theta = bellman (xt, ut, Q_bar, K)
%
%   xt:    state sequence of length N
%   ut:    input sequence of length N
%   Q_bar: block diagonal matrix from Q and R
%   K:     control gain
% ----------------------------------------------------------------------

function theta = bellman (xt,ut,Q_bar,K)
  N = size (xt,1);
  n = size (xt,2);
  m = size (ut,2);
  r = n+m;
  nn = r*(r+1)/2;
  z = [ xt(1:N-1,:) ut(1:N-1,:) ];
  zeta = [ xt(2:N,:) -xt(2:N,:)*K' ];
  FT = zeros (N-1,nn);
  G  = zeros (N-1,1);

  for i = 1:N-1
    z_tilde = map_quadratic_monomials(z(i,:));
    zeta_tilde = map_quadratic_monomials(zeta(i,:));
    FT(i,:) = z_tilde - zeta_tilde;
    G(i) = z(i,:)*Q_bar*z(i,:)';
  end

  % Solve for the non-redundant vector form of theta
  theta_v = FT\G;
  theta = zeros (r,r);
  loc = 1;
           
  for i = 1:r
    theta(i:end,i) = theta_v(loc:loc+r-i);
    loc = loc+r-i+1;
  end
  theta = theta + theta' - diag(diag(theta));

end


% ----------------------------------------------------------------------
% Data-driven design of a dead-beat controller via state feedack
%
%   K_db = dead_beat (ut, xt)
%
%    ut:    input data (persistently exciting)
%    xt:    state measurements
% ----------------------------------------------------------------------
           
function K_db = dead_beat (ut,xt)
  h0x = xt(1:end-1,:)';
  h1x = xt(2:end,:)';
  h0u = ut(1:end-1,:)';
           
  Gamma = pinv (h0x);
  Xi = null (h0x);
  A_bar = h1x*Gamma;
  B_bar = h1x*Xi;

  % Design the dead-beat contoller by pole placement to all zero poles
  H_bar = place (A_bar, B_bar, 0.005*rand (1,size(A_bar,1)));
  K_db  = - h0u*(Gamma - Xi*H_bar);
end

% ------------------------------------------------------------------------
% The mapping from z to z_tilde with no redundant quadratic monomials, 
% where z and z_tilde are assumed to be row vectors.
%
%     z_tilde = map_quadratic_monomials (z)
%
% ------------------------------------------------------------------------
           
function z_tilde = map_quadratic_monomials (z)
  r = length(z);
  kz = reshape(kron(z,z),r,r);
  kz = 2*kz-diag(diag(kz));
  z_tilde = zeros(1,r*(r+1)/2);
  loc = 1;
           
  for i = 1:r
    z_tilde(loc:loc+r-i) = kz(i:end,i);
    loc = loc+r-i+1;
  end
end

% ----------------------------------------------------------------------
% Define discrete-time system of batch reactor
% 
%   [sysd,A,B,C,D,n,m] = batch_system ()
%
%    sysd:    system definition of discretized system
%    A,B,C,D: related system matrices
%    n,m:     number of states and inputs, respectively
% ----------------------------------------------------------------------
           
function [sysd,A,B,C,D,n,m] = batch_system ()
  Ac = [  1.38   -0.2077  6.715 -5.676;
         -0.5814 -4.29    0      0.675;
          1.067   4.273  -6.654  5.893;
          0.048   4.273   1.343 -2.104 ];
  Bc = [ 0      0;
         5.679  0;
         1.136 -3.146;
         1.136  0; ];

  n = size (Ac,1);
  m = size (Bc,2);
  Cc = eye (n,n);
  Dc = zeros (n,m);
  sysc = ss(Ac,Bc,Cc,Dc);
  T = 0.1;
  sysd = c2d (sysc, T);
  [A,B,C,D] = ssdata (sysd);
end
