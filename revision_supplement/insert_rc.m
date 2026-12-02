function insert_rc(bat)
% Apply the polarization correction outside the linked battery mask.
sys = get_param(bat,'Parent');
if getSimulinkBlockHandle([sys '/RC terminal voltage']) ~= -1, return; end
% Native Info.BattSoc is a ratio. The downstream logging bus converts it to %.
add_block('simulink/Signal Routing/Bus Selector',[sys '/RC state'],'OutputSignals','BattSoc');
add_block('simulink/Lookup Tables/1-D Lookup Table',[sys '/RC open circuit pack V'], ...
    'BreakpointsForDimension1','PlntBattSocBpt','Table','PlntBattNumCellSer*PlntBattOpenCircVTbl','ExtrapMethod','Clip');
add_block('simulink/Math Operations/Sum',[sys '/Original drop'],'Inputs','+-');
% Series split: Vnew = Vstatic + .25*(drop - lowpass(drop)).
a=exp(-.1/10);
add_block('simulink/Discrete/Discrete Transfer Fcn',[sys '/RC correction'], ...
    'Numerator',mat2str([.25 -.25],17),'Denominator',mat2str([1 -a],17),'SampleTime','0.1','InitialStates','0');
add_block('simulink/Math Operations/Sum',[sys '/RC terminal voltage'],'Inputs','++');
add_block('simulink/Signal Routing/Bus Assignment',[sys '/RC info'],'AssignedSignals','BattVolt');
dst={'BattVolt/1','Thermal and Accessory Power System/5','Signals for BMS/3'};
for i=1:numel(dst), delete_line(sys,'Lithium Ion Battery Pack/2',dst{i}); end
delete_line(sys,'Lithium Ion Battery Pack/1','Bus Creator/1');
wire=@(a,b) add_line(sys,a,b,'autorouting','on');
wire('Lithium Ion Battery Pack/1','RC state/1');
wire('RC state/1','RC open circuit pack V/1'); wire('RC open circuit pack V/1','Original drop/1');
wire('Lithium Ion Battery Pack/2','Original drop/2'); wire('Original drop/1','RC correction/1');
wire('Lithium Ion Battery Pack/2','RC terminal voltage/1'); wire('RC correction/1','RC terminal voltage/2');
wire('Lithium Ion Battery Pack/1','RC info/1'); wire('RC terminal voltage/1','RC info/2'); wire('RC info/1','Bus Creator/1');
for i=1:numel(dst), wire('RC terminal voltage/1',dst{i}); end
end
