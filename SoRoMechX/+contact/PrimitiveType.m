% +contact/PrimitiveType.m
classdef PrimitiveType
    % CONTACT.PRIMITIVETYPE
    %
    % 几何原语类型枚举：
    %   - Capsule：杆单元（线段 + 半径）
    %   - Triangle：三角面单元（壳/障碍）
    %
    % 后续可扩展：Sphere, Plane, Box, Vertex, ...
    
    enumeration
        Capsule
        Triangle
    end
end
