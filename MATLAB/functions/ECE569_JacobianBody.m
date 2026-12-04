function Jb = ECE569_JacobianBody(Blist, thetalist)
% *** CHAPTER 5: VELOCITY KINEMATICS AND STATICS ***
% Takes Blist: The joint screw axes in the end-effector frame when the
%              manipulator is at the home position, in the format of a 
%              matrix with the screw axes as the columns,
%       thetalist: A list of joint coordinates.
% Returns the corresponding body Jacobian (6xn real numbers).
% Example Input:
% 
% clear; clc;
% Blist = [[0; 0; 1;   0; 0.2; 0.2], ...
%        [1; 0; 0;   2;   0;   3], ...
%        [0; 1; 0;   0;   2;   1], ...
%        [1; 0; 0; 0.2; 0.3; 0.4]];
% thetalist = [0.2; 1.1; 0.1; 1.2];
% Jb = JacobianBody(Blist, thetalist)
% 
% Output:
% Jb =
%   -0.0453    0.9950         0    1.0000
%    0.7436    0.0930    0.3624         0
%   -0.6671    0.0362   -0.9320         0
%    2.3259    1.6681    0.5641    0.2000
%   -1.4432    2.9456    1.4331    0.3000
%   -2.0664    1.8288   -1.5887    0.4000

Jb = Blist;
T = eye(6);
for i=length(thetalist)-1:-1:1
    w = Blist(1:3,i+1)/norm(Blist(1:3,i+1));
    v = Blist(4:6,i+1);
    theta = thetalist(i+1);
    if (norm(w) == 1)
        so3mat = ECE569_VecToso3(w);
        w_exp = eye(3) + sin(theta)*so3mat + (1 - cos(theta))*so3mat^2;
        newT = [w_exp (eye(3)-w_exp)*cross(w,v)+w*w'*v*theta; 0 0 0 1 ];
    else
        newT = [eye(3) v*theta; 0 0 0 1];
    end
    R = newT(1:3, 1:3);
    p = newT(1:3, 4);
    newT = [R' -R'*p; 0 0 0 1];
    T = T * ECE569_Adjoint(newT);
	Jb(:, i) = T * Jb(:, i);
end
end