function R = rotMin(a, b)
    % unit vectors
    u = a / norm(a);
    v = b / norm(b);

    % if parallel or anti-parallel
    if norm(cross(u, v)) < 1e-12
        if dot(u, v) > 0
            R = eye(3); % same direction
        else
            % opposite direction: find any axis perpendicular to u
            % pick the smallest-index nonzero element
            [~, idx] = max(abs(u));
            tmp = zeros(3,1); 
            tmp(mod(idx,3)+1) = 1; 
            k = cross(u, tmp);
            k = k / norm(k);
            R = axisAngleToRot(k, pi);
        end
        return;
    end

    % general case
    k = cross(u, v);  
    k = k / norm(k);
    theta = acos(dot(u, v));

    R = axisAngleToRot(k, theta);
end

function R = axisAngleToRot(k, theta)
    K = [  0    -k(3)  k(2);
          k(3)   0    -k(1);
         -k(2)  k(1)   0   ];
    R = eye(3) + sin(theta)*K + (1-cos(theta))*(K*K);
end