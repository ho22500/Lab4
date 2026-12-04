function T = ECE569_FKinSpace(M, Slist, thetalist)
% *** CHAPTER 4: FORWARD KINEMATICS ***
% Takes M: the home configuration (position and orientation) of the 
%          end-effector,
%       Slist: The joint screw axes in the space frame when the manipulator
%              is at the home position,
%       thetalist: A list of joint coordinates.
% Returns T in SE(3) representing the end-effector frame, when the joints 
% are at the specified coordinates (i.t.o Space Frame).
% Example Inputs:
% 
% clear; clc;
% M = [[-1, 0, 0, 0]; [0, 1, 0, 6]; [0, 0, -1, 2]; [0, 0, 0, 1]];
% Slist = [[0; 0;  1;  4; 0;    0], ...
%        [0; 0;  0;  0; 1;    0], ...
%        [0; 0; -1; -6; 0; -0.1]];
% thetalist =[pi / 2; 3; pi];
% T = FKinSpace(M, Slist, thetalist)
% 
% Output:
% T =
%   -0.0000    1.0000         0   -5.0000
%    1.0000    0.0000         0    4.0000
%         0         0   -1.0000    1.6858
%         0         0         0    1.0000

T = M;
for i = size(thetalist, 1):-1:1
    w = Slist(1:3,i)/norm(Slist(1:3,i));
    v = Slist(4:6,i);
    theta = thetalist(i);
    if (norm(w) == 1)
        so3mat = ECE569_VecToso3(w);
        w_exp = eye(3) + sin(theta)*so3mat + (1 - cos(theta))*so3mat^2;
        T = [w_exp (eye(3)-w_exp)*cross(w,v)+w*w'*v*theta; 0 0 0 1 ] * T;
    else
        T = [eye(3) v*theta; 0 0 0 1] * T;
    end
end
end