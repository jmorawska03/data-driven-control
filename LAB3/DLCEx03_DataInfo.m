% ---------------------------------------------------------------------
%
% DLC exercise on data informativity of measured datasets
%
% ---------------------------------------------------------------------
%
%   DLCEx04_DataInfo_Sol (d)
%   d: number of dataset (1, 2 or 3), default d = 1
%
% ---------------------------------------------------------------------

function DLCEx04_DataInfo_Sol (varargin)
  
  if exist ('OCTAVE_HOME','builtin') == 5
    pkg load control;
  end

  % -------------------------------------------------------------------
  % The argument from the user

  d = 1;
  if nargin > 0
    d = varargin{1};
    if nargin > 1
      warning ('Only 1 argument d expected, ignoring the rest');
    end
  end

  d_allowed = [1 2 3];
  if ~ (isscalar (d) && ~ isempty (d_allowed (d_allowed==d)))
    error ('First argument d must be an integer between %d and %d',...
           d_allowed(1), d_allowed (end));
  end

  % Read collected data and build Hankel matrices
  % -------------------------------------------------------------------

  data_u = sprintf ('data_u_%d.dat', d);
  data_x = sprintf ('data_x_%d.dat', d);
  if ~ (exist (data_u, 'file') && exist (data_x, 'file'))
    error (['\n  File\n    %s and/or\n    %s\n  not found!\n',...
            '  Please download the data files from Stud.IP\n',...
            '  and put them into the same folder as this script.'],...
           data_u, data_x);
  end

  u_t = load (data_u);
  x_t = load (data_x);
  N = size (u_t,1) - 1;

  % The required Hankel matrices
  Hu  = H (1, u_t(1:N,:));
  Hx  = H (1, x_t(1:N,:));
  Hxp = H (1, x_t(2:N+1,:));

  [sysd,A,B,~,~,n,m] = batch_system ();

  % Data informativity for system identification
  % -------------------------------------------------------------------

  % Test the rank condition
  Hxu = [ Hx ; Hu ];
  if rank (Hxu) == n+m
    fprintf ('Data is informative for system identification\n');
    M  = Hxp * pinv (Hxu);
    As = M(:,1:n)
    Bs = M(:,n+1:end)
    A_error = As - A
    B_error = Bs - B
  else
    fprintf ('Data is NOT informative for system identification\n');
  end

  % Data informativity for controllability
  % -------------------------------------------------------------------

  ok = '';
  if rank (Hxp) < n
    ok = ' NOT';
  else
    sigma = eig (Hx * pinv (Hxp));
    for i = 1:n
      lambda = 1/sigma(i);
      fprintf ('    Test %02d/%02d: lambda = %10.3e ... ', i, n, lambda);
      if rank (Hxp - lambda*Hx) == n
        fprintf ('OK\n');
      else
        fprintf ('NOT OK\n');
        ok = ' NOT';
        break
      end
    end
  end

  fprintf ('\n');
  fprintf ('Data is%s informative for controllability\n', ok);

  % Data informativity for stabilizability
  % -------------------------------------------------------------------

  ok = '';
  if rank (Hxp - Hx) < n
    ok = ' NOT';
  else
    sigma = eig (Hx * pinv (Hxp - Hx));
    for i = 1:n
      lambda = 1/sigma(i) + 1;
      fprintf ('    Test %02d/%02d: lambda = %10.3e ... ', i, n, lambda);
      if rank (Hxp - lambda*Hx) == n
        fprintf ('OK\n');
      else
        fprintf ('NOT OK\n');
        ok = ' NOT';
        break
      end
    end
  end

  fprintf ('\n');
  fprintf ('Data is%s informative for stabilizability\n', ok);

  % Data informativity for stabilization by state feedback
  % -------------------------------------------------------------------

  sdpopt = sdpsettings('solver','sedumi','verbose',1,'debug',1,'warning',1);
  sdpopt.sedumi.numtol = 1e-6;
  sdpopt.sedumi.eps = 1e-9;

  % Formulate the LMI problem
  theta = sdpvar (N,n);
  X = sdpvar (n,n,'symmetric');
  F  = [ [X Hxp*theta ; theta'*Hxp' X] >= 1e-6 ];
  F  = [ F, X == Hx*theta ];
  st = optimize (F, [], sdpopt);

  if st.problem
    fprintf ('Data is NOT informative for system stabilization\n');
  else
    fprintf ('Data is informative for system stabilization\n');
    ths = value (theta);
    Xs  = value (X);
    K = Hu*ths/Xs
    eig_closed_loop = eig (A + B*K)
  end

  % Data informativity for linear quadratic regulation
  % -------------------------------------------------------------------

  % Formulate the LMI problem
  Q = eye (n,n);
  R = eye (m,m);
  theta = sdpvar (N,n);
  X = sdpvar (n,n,'symmetric');
  
  F  = [ Hx*theta == X ];
  F  = [ F, Hu*theta == zeros(m,n) ];
  F  = [ F, Q*Hxp*theta == zeros(n,n) ];
  F  = [ F, [X Hxp*theta ; theta'*Hxp' X] >= 1e-9 ];
  sdpopt.sedumi.numtol = 1e-4;
  sdpopt.sedumi.eps = 1e-6;
  st = optimize (F, [], sdpopt);

  if st.problem
    fprintf ('Data is NOT informative for solving the LQR problem\n');
  else
    fprintf ('Data is informative for solving the LQR problem\n');
    P  = sdpvar (n,n,'symmetric');
    F  = [ P >= 0 ];
    F  = [ F, Hx'*P*Hx - Hxp'*P*Hxp - Hx'*Q*Hx - Hu'*R*Hu <= 0 ];
    st = optimize (F, -trace(P), sdpopt);

    if st.problem
      fprintf ('Error while solving LMI for P, error code: %d\n', st.problem);
    else
      Ps = value (P);
      X  = sdpvar (N,n);
      F  = [ Hx*X == eye(n,n) ];
      F  = [ F, (Hx'*Ps*Hx - Hxp'*Ps*Hxp - Hx'*Q*Hx - Hu'*R*Hu)*X == zeros(N,n) ];
      sdpopt.sedumi.numtol = 1e-4;
      sdpopt.sedumi.eps = 1e-4;
      st = optimize (F, [], sdpopt);

      if st.problem
        fprintf ('Error while solving LMI for pseudoinverse Hx, error code: %d\n', st.problem);
      else
        Xs = value (X);
        K = Hu*Xs
        eig_closed_loop = eig (A + B*K)
        K_lqr = -lqr (sysd, Q, R)
      end
    end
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
%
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

% ----------------------------------------------------------------------
% Hankel matrix (the internal hankel() funciton is not useful for 
% vector-valued signals)
%
%   H (L,z)
%
%       L: Depth of the Hankel matrix
%       z: Signal sequence as N x m matrix where
%          N: the length of the sequence
%          m: the dimension of the signal
%
%   Returns the Hankel matrix
%
% ----------------------------------------------------------------------

function Hankel = H (L,z)
  N = size (z,1);
  m = size (z,2);
  Hankel = zeros (L*m,N-L+1);

  for i = 1:N-L+1
    for j = 0:L-1
      Hankel(j*m+1:j*m+m,i) = z(i+j,:)';
    end
  end

end
