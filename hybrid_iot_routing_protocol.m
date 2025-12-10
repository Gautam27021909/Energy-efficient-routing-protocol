clear; clc; close all;


NUM_NODES      = 50;
FIELD_SIZE     = 100.0;     
INITIAL_ENERGY = 5.0;     
ROUNDS         = 10000;
CH_PERCENTAGE  = 0.10;    
BS_POSITION    = [50.0, 150.0]; 

E_ELEC   = 50e-9;      
E_AMP    = 100e-12;  
PKT_SIZE = 4000;      


SENSOR_THRESHOLD   = 0.3;
HEARTBEAT_INTERVAL = 5; 


W_ENERGY   = 0.6;
W_DEGREE   = 0.3;
W_DISTANCE = 0.1; 


nodes = struct();
for i = 1:NUM_NODES
    nodes(i).id    = i;
    nodes(i).x     = rand() * FIELD_SIZE;
    nodes(i).y     = rand() * FIELD_SIZE;
    nodes(i).E     = INITIAL_ENERGY;
    nodes(i).alive = true;
    nodes(i).isCH  = false;
    nodes(i).clusterId = NaN;
    nodes(i).lastSensorValue = rand(); % 0–1
end

fprintf('Starting Hybrid IoT Energy-Efficient Routing Simulation (MATLAB)...\n');

historyAlive  = zeros(1, ROUNDS);
historyEnergy = zeros(1, ROUNDS);

for r = 1:ROUNDS
 
    [nodes, chIds, ok] = selectClusterHeads(nodes, BS_POSITION, ...
        CH_PERCENTAGE, W_ENERGY, W_DEGREE, W_DISTANCE);
    if ~ok
        fprintf('Round %d: no alive nodes, stopping.\n', r);
        historyAlive(r:end)  = 0;
        historyEnergy(r:end) = 0;
        break;
    end
    

    nodes = formClusters(nodes, chIds);
    
    fprintf('\n=== Round %d | CHs: %s ===\n', r, mat2str(chIds));

    packetsToCH = 0;
    packetsToBS = 0;
    
    for i = 1:NUM_NODES
        if ~nodes(i).alive || nodes(i).isCH
            continue;
        end
        
        newVal = rand();
        diff   = abs(newVal - nodes(i).lastSensorValue);
        nodes(i).lastSensorValue = newVal;
        
        shouldSend = false;
        if diff >= SENSOR_THRESHOLD
            shouldSend = true;
        elseif mod(r, HEARTBEAT_INTERVAL) == 0
            shouldSend = true;
        end
        
        if shouldSend && ~isnan(nodes(i).clusterId)
            chIdx = nodes(i).clusterId;
            if ~nodes(chIdx).alive
                continue;
            end
            
            d = distance(nodes(i).x, nodes(i).y, nodes(chIdx).x, nodes(chIdx).y);
            eTx = txCost(d, PKT_SIZE, E_ELEC, E_AMP);
            eRx = rxCost(PKT_SIZE, E_ELEC);
            
            [nodes(i), died1]     = consume(nodes(i), eTx);
            [nodes(chIdx), died2] = consume(nodes(chIdx), eRx);
            
            if ~(died1 || died2)
                packetsToCH = packetsToCH + 1;
            end
        end
    end
    

    for i = 1:NUM_NODES
        if ~nodes(i).alive || ~nodes(i).isCH
            continue;
        end
        
        dBS = distance(nodes(i).x, nodes(i).y, BS_POSITION(1), BS_POSITION(2));
        eTxBS = txCost(dBS, PKT_SIZE, E_ELEC, E_AMP);
        [nodes(i), died] = consume(nodes(i), eTxBS);
        if ~died
            packetsToBS = packetsToBS + 1;
        end
    end
    
    aliveCount = sum([nodes.alive]);
    avgEnergy  = mean([nodes.E]);
    
    fprintf('Packets to CH: %d, Packets to BS: %d\n', packetsToCH, packetsToBS);
    fprintf('Alive nodes: %d/%d, Avg energy: %.3f J\n', aliveCount, NUM_NODES, avgEnergy);
    
    historyAlive(r)  = aliveCount;
    historyEnergy(r) = avgEnergy;
end

fprintf('\nSimulation finished. Final node energies (first 10 nodes):\n');
disp([nodes(1: min(10,NUM_NODES)).E]);

roundAxis = 1:ROUNDS;

figure;
plot(roundAxis, historyAlive, 'LineWidth', 1.5);
xlabel('Round');
ylabel('Alive Nodes');
title('Alive Nodes per Round');
grid on;

figure;
plot(roundAxis, historyEnergy, 'LineWidth', 1.5);
xlabel('Round');
ylabel('Average Energy (J)');
title('Average Node Energy per Round');
grid on;


function d = distance(x1, y1, x2, y2)
    d = sqrt((x1 - x2).^2 + (y1 - y2).^2);
end

function e = txCost(d, pktSize, E_ELEC, E_AMP)
    e = E_ELEC * pktSize + E_AMP * pktSize .* (d.^2);
end

function e = rxCost(pktSize, E_ELEC)
    e = E_ELEC * pktSize;
end

function [node, died] = consume(node, amount)
    died = false;
    if ~node.alive
        return;
    end
    node.E = node.E - amount;
    if node.E <= 0
        node.E = 0;
        node.alive = false;
        died = true;
    end
end

function [nodes, chIds, ok] = selectClusterHeads(nodes, bsPos, ...
    chPercentage, W_ENERGY, W_DEGREE, W_DISTANCE)

    NUM_NODES = numel(nodes);
    aliveIdx  = find([nodes.alive]);
    if isempty(aliveIdx)
        chIds = [];
        ok = false;
        return;
    end
    
    commRange = 40.0;
    degrees = zeros(1, NUM_NODES);
    for i = 1:NUM_NODES
        if ~nodes(i).alive, continue; end
        for j = i+1:NUM_NODES
            if ~nodes(j).alive, continue; end
            d = distance(nodes(i).x, nodes(i).y, nodes(j).x, nodes(j).y);
            if d <= commRange
                degrees(i) = degrees(i) + 1;
                degrees(j) = degrees(j) + 1;
            end
        end
    end
    
    energies = [nodes.E];
    dists    = zeros(1, NUM_NODES);
    for i = 1:NUM_NODES
        dists(i) = distance(nodes(i).x, nodes(i).y, bsPos(1), bsPos(2));
    end
    
    maxE   = max(energies(aliveIdx));
    maxDeg = max(degrees(aliveIdx));
    if maxDeg == 0, maxDeg = 1; end
    maxD   = max(dists(aliveIdx));
    if maxD == 0, maxD = 1; end
    
    scores = -inf(1, NUM_NODES);
    for i = aliveIdx
        eNorm   = energies(i) / maxE;
        dNorm   = degrees(i) / maxDeg;
        distNorm= dists(i) / maxD;
        scores(i) = W_ENERGY * eNorm + W_DEGREE * dNorm - W_DISTANCE * distNorm;
    end
    
    [~, sortedIdx] = sort(scores, 'descend');
    k = max(1, round(numel(aliveIdx) * chPercentage));
    chCandidates = sortedIdx(1:k);
    
    chIds = chCandidates(~isinf(scores(chCandidates)));
    if isempty(chIds)
        ok = false;
        return;
    end

    for i = 1:NUM_NODES
        nodes(i).isCH = ismember(i, chIds);
        nodes(i).clusterId = NaN;
    end
    
    ok = true;
end

function nodes = formClusters(nodes, chIds)
    NUM_NODES = numel(nodes);
    for i = 1:NUM_NODES
        if ~nodes(i).alive || nodes(i).isCH
            continue;
        end
        
        bestCH   = NaN;
        bestDist = inf;
        for ch = chIds
            if ~nodes(ch).alive, continue; end
            d = distance(nodes(i).x, nodes(i).y, nodes(ch).x, nodes(ch).y);
            if d < bestDist
                bestDist = d;
                bestCH   = ch;
            end
        end
        
        if ~isnan(bestCH)
            nodes(i).clusterId = bestCH;
        end
    end
end
