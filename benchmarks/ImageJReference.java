import ij.IJ;
import ij.ImagePlus;
import ij.process.ImageProcessor;
import ij.process.ByteProcessor;
import ij.process.ImageStatistics;
import ij.plugin.filter.EDM;
import ij.plugin.filter.ParticleAnalyzer;
import ij.measure.Measurements;
import ij.measure.ResultsTable;
import ij.Prefs;
import java.nio.file.*;
import java.util.Locale;

public class ImageJReference {
    public static void main(String[] args) throws Exception {
        Locale.setDefault(Locale.US);
        if (args.length!=2) throw new IllegalArgumentException("input TIFF, output mask TIFF");
        ImagePlus imp=IJ.openImage(args[0]);
        if (imp==null || imp.getStackSize()!=1 || imp.getBitDepth()!=16) throw new IllegalArgumentException("Expected 16-bit single plane");
        ImageProcessor ip=imp.getProcessor();
        ip.setAutoThreshold("Otsu dark");
        double threshold=ip.getMinThreshold();
        byte[] pixels=new byte[ip.getWidth()*ip.getHeight()];
        for(int i=0;i<pixels.length;i++) if(ip.get(i)>=threshold) pixels[i]=(byte)255;
        ByteProcessor bp=new ByteProcessor(ip.getWidth(),ip.getHeight(),pixels);
        Prefs.blackBackground=true;
        new EDM().toWatershed(bp);
        ImagePlus mask=new ImagePlus("mask",bp);
        IJ.saveAsTiff(mask,args[1]);
        bp.setThreshold(255,255,ImageProcessor.NO_LUT_UPDATE);
        ResultsTable rt=new ResultsTable();
        ParticleAnalyzer pa=new ParticleAnalyzer(ParticleAnalyzer.SHOW_NONE,Measurements.AREA|Measurements.MEAN|Measurements.INTEGRATED_DENSITY,rt,20,Double.POSITIVE_INFINITY,0,1);
        if (!pa.analyze(mask)) throw new IllegalStateException("ParticleAnalyzer failed");
        double area=0;
        for(int i=0;i<rt.size();i++)area+=rt.getValue("Area",i);
        System.out.println("RESULT,"+IJ.getVersion()+","+threshold+","+rt.size()+","+area);
    }
}
