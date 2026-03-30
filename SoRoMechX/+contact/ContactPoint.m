classdef ContactPoint
    % CONTACT.CONTACTPOINT
    %
    % 几何接触点描述，用于从检测层传递到接触力学层。
    % 目前字段设计为通用，将来可支持：
    %   - line-line  (rod-rod, edge-edge)
    %   - line-face  (rod-shell, edge-triangle)
    %   - point-face (node-triangle, sphere-triangle)
    %   - point-line (node-edge)
    %
    
    properties
        % --- 标识 ---
        objectA    (1,1) double = NaN   % SceneObject 索引（1-based）
        objectB    (1,1) double = NaN
        
        primA      (1,1) double = NaN   % geomProxy.primitives 中的索引
        primB      (1,1) double = NaN
        
        % 物理语义类型（谁跟谁接触：rod-rod, rod-shell, rigid-rod ...）
        type       char      = ''       % e.g. 'rod-rod', 'rod-shell', ...
        
        % 几何接触类型（line-line, line-face, point-face, point-line）
        geomType   char      = ''       % e.g. 'line-line'
        
        % --- 几何信息（世界系） ---
        pointA     double    = [NaN; NaN; NaN]   % 接触点在 A 侧表面的位置
        pointB     double    = [NaN; NaN; NaN]   % 接触点在 B 侧表面的位置
        
        normal     double    = [NaN; NaN; NaN]   % 单位法向，约定：从 A 指向 B
        
        gap        (1,1) double = NaN   % 几何间隙：>0 分离，=0 相切，<0 穿透
        depth      (1,1) double = 0.0   % 穿透深度：max(0, -gap)
        
        % --- 局部参数（供 kinematics / Jacobian 使用） ---
        % 对 A 侧：例如 rod 的 elemId + 线参数 s；面单元的 faceId + bary 等
        featureA   struct    = struct()
        
        % 对 B 侧：
        featureB   struct    = struct()
    end
end
