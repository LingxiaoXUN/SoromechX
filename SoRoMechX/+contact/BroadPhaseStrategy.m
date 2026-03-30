% +contact/BroadPhaseStrategy.m
classdef (Abstract) BroadPhaseStrategy < handle
    % CONTACT.BROADPHASESTRATEGY
    %
    % Broad-phase 碰撞候选对搜索策略的抽象接口。
    %   - 不关心 narrow-phase 几何，仅在 AABB 等粗粒度层面工作。
    %
    % 输入：SceneGeometryProxy
    % 输出：candidatePairs（候选原语对）
    
    methods (Abstract)
        candidatePairs = findPairs(obj, geomProxy)
    end
end
