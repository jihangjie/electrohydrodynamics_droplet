%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Write saved snapshots in the V0 data format
%
% Input:
% result : run structure containing param, out_dir, and snapshots.
%
% Output:
% Files : out.dat (surface fields) and out1.dat (scalar diagnostics).
%
% Write each saved snapshot using output0 and output1. These files supply
% plot_H, plot_HC, and Fig4b with their original column layouts. Existing
% files in the output folder are overwritten.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function write_outputs(result)

    p=result.param; p.folderName=result.out_dir; p.i_plot=0;
    p.fid_out=fopen(fullfile(result.out_dir,'out.dat'),'w');
    p.fid_out1=fopen(fullfile(result.out_dir,'out1.dat'),'w');
    assert(p.fid_out>=0 && p.fid_out1>=0,'Cannot open output files.');

    cleanup=onCleanup(@() close_files(p.fid_out,p.fid_out1));
    for k=1:numel(result.snapshots)
        s=result.snapshots(k); p.tt=s.time;
        p.xa=s.x(1); p.xb=s.x(end); p.dx=s.x(2)-s.x(1); p.N=numel(s.x);
        p=output0(s.h,s.c,s.phi,s.Vtau,s.Vn,p);
        output1(s.h,s.c,p);
    end
end

function close_files(a,b)
    fclose(a); fclose(b);
end
