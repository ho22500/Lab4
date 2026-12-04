function T = ECE569_FKinBody(M, Blist, thetalist)
% *** CHAPTER 4: FORWARD KINEMATICS ***
% Takes M: the home configuration (position and orientation) of the
%          end-effector,
%       Blist: The joint screw axes in the end-effector frame when the 
%              manipulator is at the home position,
%       thetalist: A list of joint coordinates.
% Returns T in SE(3) representing the end-effector frame when the joints 
% are at the specified coordinates (i.t.o Body Frame).
% Example Inputs:
% 
% clear; clc;
% M = [[-1, 0, 0, 0]; [0, 1, 0, 6]; [0, 0, -1, 2]; [0, 0, 0, 1]];
% Blist = [[0; 0; -1; 2; 0; 0], [0; 0; 0; 0; 1; 0], [0; 0; 1; 0; 0; 0.1]];
% thetalist = [pi / 2; 3; pi];
% T = FKinBody(M, Blist, thetalist)
% 
% Output:
% T =
%   -0.0000    1.0000         0   -5.0000
%    1.0000    0.0000         0    4.0000
%         0         0   -1.0000    1.6858
%         0         0         0    1.0000

T = M;
for i = 1:size(thetalist, 1)
    w = Blist(1:3,i)/norm(Blist(1:3,i));
    v = Blist(4:6,i);
    theta = thetalist(i);
    if (norm(w) == 1)
        so3mat = ECE569_VecToso3(w);
        w_exp = eye(3) + sin(theta)*so3mat + (1 - cos(theta))*so3mat^2;
        T = T* [w_exp (eye(3)-w_exp)*cross(w,v)+w*w'*v*theta; 0 0 0 1 ];
    else
        T = T * [eye(3) v*theta; 0 0 0 1];
    end
end
end