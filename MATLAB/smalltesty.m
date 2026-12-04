function x = skewsym(w) 
    x = [0 -w(3) w(2); w(3) 0 -w(1); -w(2) w(1) 0];
end

function x = wexp(w, theta)
    % calculate rotational matrix R = e^(w_hat*theta)
    x = eye(3) + sin(theta)*skewsym(w) + (1 - cos(theta))*skewsym(w)^2;
end

function x = screwexp(w, v, theta)
    % calculate translational matrix T = e^(S_hat*theta)
    if (norm(w) == 1)
        w_exp = wexp(w, theta);
        x = zeros(4, 4);
        x(1:3, 1:3) = w_exp;
        x(4, 4) = 1;
        x(1:3, 4) = (eye(3) - w_exp) * cross(w, v) + w * w' * v * theta;
    else
        x = eye(4);
        x(1:3, 4) = v * theta;
    end
end

w=[0;0;0];
v=[0;1;0];
theta=3;

screwexp(w,v,theta)

so3mat = ECE569_VecToso3(w);
w_exp = eye(3) + sin(theta)*so3mat + (1 - cos(theta))*so3mat^2;
[w_exp (eye(3)-w_exp)*cross(w,v)+w*w'*v*theta; 0 0 0 1 ]
[eye(3) v*theta; 0 0 0 1]