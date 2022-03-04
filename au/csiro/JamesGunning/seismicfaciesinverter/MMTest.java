package au.csiro.JamesGunning.seismicfaciesinverter;

import au.csiro.JamesGunning.seismicfaciesinverter.SeismicFaciesInverter.InversionStyle;

public class MMTest
{
    private static double upperValue = 6300; // These two are the inversion window
    private static double lowerValue = 6500;
    private static double zStart = 6200; // These two are the extends of the geometry
    private static double zStop = 6600; 
    private static double zStep = 4; // And this is the sample interval.
    
    private static double[] waveletFS = { -211313.35826073, 1673556.05350615, 696528.14318728, 2734056.95785488, -291254.86555678, 2917579.37211202, -310746.85100302, 1969396.78497405, 3393085.82962251, 4132192.19121742, 1.452480086270447E7, 1.881165365370042E7, 1.752950791548872E7, 1.274527750329843E7, -6429880.4867074, -8371259.59658827, -1.230577299008832E7, -1203767.92688345, 2.696501451071888E7, 4.015945475631646E7, 7.709986991707456E7, 1.0851627801235664E8, 1.3586894839815217E8, 1.6949590488849738E8, 1.1930078067709872E8, 671282.10447086, -1.7186099240046284E8, -3.1447183603987503E8, -2.5625201108615255E8, 1.616065885115965E7, 4.881124364121438E8, 9.19558087875453E8, 1.159379316522424E9, 9.814560782061777E8, 5.504774198677609E8, 1.1023403704304194E8, -1.2603369334535287E8, -1.8340451452656168E8, -1.603850165462282E8, -1.258268755290459E8, -1.1124586830185366E8, -9.336182625577058E7, -8.96363922469973E7, -8.870470200512502E7, -6.88155753887337E7, -3.9557749702134E7, -15831.9810189, 1.322370466089619E7, 1901978.88886184, -7887684.96914978, -1.770745695120686E7, -1.356006892723521E7, -157773.65280432, -220166.22048352, 3306978.96187722, -1702129.05422461, -4381797.65854819, -1750179.22945834, -2967554.07247385, -1315474.82514422, 2197118.44557322, -622872.55066122, 1439737.56644633, -1005784.73092386, 0.0 };
    private static double[] trace50ValsAcrossGeoemtryExtents = { 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 18665.8828125, -147829.75, -61526.2265625, -241506.6875, 25727.3359375, -257717.6875, 8783.23046875, -26132.41796875, -238194.25, -123501.0625, -1308742.0, -1403966.0, -1575878.0, -951862.875, 867689.375, 1104464.0, 2370017.0, 1768016.0, -833464.0, -2421569.0, -7378410.0, -1.0324994E7, -1.3088677E7, -1.5078367E7, -8156269.0, 3488097.0, 2.1991376E7, 3.736368E7, 3.4637104E7, 1.354452E7, -3.2578128E7, -8.1167776E7, -1.1759208E8, -1.14472832E8, -7.1260608E7, -8309757.0, 5.42492E7, 9.742768E7, 1.16578368E8, 9.7809312E7, 5.8451808E7, 1.7984176E7, -3215072.0, -8365092.0, -8088578.0, -7620387.0, -9825252.0, -9414990.0, -8085833.0, -7138787.0, -4514519.0, -2296446.0, 12538.09375, 1187533.0, -124107.4375, -546387.0, -1177091.0, -1043199.6875, 248195.5625, 96751.5625, 98037.0, -95333.625, -514232.0625, -65754.375, -262132.125, -116199.4375, 194077.4375, -55020.02734375, 127175.9375, -88843.6875, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0 }; 
    private static double[] trace50ValsWithinInversionWindow = { -238194.25, -123501.0625, -1308742.0, -1403966.0, -1575878.0, -951862.875, 867689.375, 1104464.0, 2370017.0, 1768016.0, -833464.0, -2421569.0, -7378410.0, -1.0324994E7, -1.3088677E7, -1.5078367E7, -8156269.0, 3488097.0, 2.1991376E7, 3.736368E7, 3.4637104E7, 1.354452E7, -3.2578128E7, -8.1167776E7, -1.1759208E8, -1.14472832E8, -7.1260608E7, -8309757.0, 5.42492E7, 9.742768E7, 1.16578368E8, 9.7809312E7, 5.8451808E7, 1.7984176E7, -3215072.0, -8365092.0, -8088578.0, -7620387.0, -9825252.0, -9414990.0, -8085833.0, -7138787.0, -4514519.0, -2296446.0, 12538.09375, 1187533.0, -124107.4375, -546387.0, -1177091.0, -1043199.6875, 248195.5625 };
    
    public static void main(String[] args)
    {
        new MMTest();
    }
    
    public MMTest()
    {
        // Create Stack
        Stack[] stacks = new Stack[1];
        Stack stack = new Stack("", "", 0);
        stack.values = toFloatArray(waveletFS);
        stack.noise_RMS = 0.25 * max(trace50ValsAcrossGeoemtryExtents); // This finds the max over ALL values of the seismic data at trace 50, not just the part within the inversion window (ie: the input)
		// JG-->
		stack.n_precursor = stack.values.length/2;
        stacks[0] = stack;
        
        
        // Create the Trends from the Facies (there will be 2 facies)
        FaciesTrend[] trends = new FaciesTrend[2];
        for (int n = 0; n < 2; n++)
        {
            // If trend 1 (ie: shale) use first value; if trend 2 (ie: sand) use second value:
            double vpIntercept =   (n == 0 ?  2790     :  2420     );
            double vpGradient =    (n == 0 ?  0.0001   :  0.001    );
            double vpSigma =       (n == 0 ?  100      :  100      );
            double vsIntercept =   (n == 0 ?  0.1      :  0.1      );
            double vsGradient =    (n == 0 ?  0.5      :  0.5      );
            double vsSigma =       (n == 0 ?  0.1      :  0.1      );
            double rhoIntercept =  (n == 0 ?  0.997    :  1.083    );
            double rhoGradient =   (n == 0 ?  0.00045  :  0.00045  );
            double rhoSigma =      (n == 0 ?  0.1      :  0.1      );
            double weight =        (n == 0 ?  0.8      :  0.2      );
            
            // Convert a and b into a + b * t0 and b * delta (where t0 = the top of the seismic)
            double vpInterceptSeismicIndex = vpIntercept + (vpGradient * zStart);
            double vpGradientSeismicIndex = vpGradient * zStep;
            
            FaciesTrend trend = new FaciesTrend();
            trend.initialWeight = weight;
            trend.Ap = vpInterceptSeismicIndex;
            trend.Bp = vpGradientSeismicIndex;
            trend.sigp = vpSigma;
            trend.As = vsIntercept;
            trend.Bs = vsGradient;
            trend.sigs = vsSigma;
            trend.Arho = rhoIntercept;
            trend.Brho = rhoGradient;
            trend.sigrho = rhoSigma;
            trend.makeOrderable = false;
            
            trends[n] = trend;
        }
        MMFaciesTrend faciesTrends = new MMFaciesTrend(trends);
        
        
        // Set up SeismicFaciesInverter object
        MMInversionReceiver receiver = new MMInversionReceiver();
        MMTraceProvider[] tracePr = new MMTraceProvider[1];
        tracePr[0] = new MMTraceProvider();
        SeismicFaciesInverter sfi = new SeismicFaciesInverter(stacks, "", "", tracePr, faciesTrends, receiver);
        
        
        // Do inversion
        boolean calculationSuccess = sfi.invert(false, false, false, false,1, InversionStyle.BULAND_OMRE, new InitialisationHeuristics(), 1.5, 1.5, 0);
        
        
        // Print outputs
        System.out.println("Calc success from main: " + calculationSuccess + ";  Calc success from receiver: " + receiver.success);
        if (calculationSuccess)
        {
            System.out.print("Vp values: ");
            for (float vp : receiver.vp) System.out.print(vp + " ");
            System.out.println();
            System.out.print("Vs values: ");
            for (float vs : receiver.vs) System.out.print(vs + " ");
            System.out.println();
            System.out.print("Rho values: ");
            for (float rho : receiver.rho) System.out.print(rho + " ");
            System.out.println();
            System.out.print("Label values: ");
            for (float label : receiver.labels) System.out.print(label + " ");
            System.out.println();
            System.out.print("Seis S: ");
			for(int i=0;i<trace50ValsWithinInversionWindow.length;i++) System.out.print(trace50ValsWithinInversionWindow[i]+" ");
			System.out.println();
			System.out.print("W W: ");
			for(int i=0;i<waveletFS.length;i++) System.out.print(waveletFS[i]+" ");
			System.out.println();
}
    }
    
    
    /**
     * TraceProvider class
     */
    private class MMTraceProvider implements TraceProvider
    {
        private boolean gotTrace = false;
        
        public boolean finish()
        {
            return true;
        }

        public float getAge(int k)
        {
            return k;
        }

        public int getLength()
        {
            return (int)Math.round((lowerValue - upperValue) / zStep) + 1;
        }

        public int getStartIndex()
        {
            return 0;
        }

        public float[] getTrace()
        {
            if (gotTrace) return null; // This gotTrace flag is used to break out of the loop that expects getTrace to return null.
            gotTrace = true;
            return toFloatArray(trace50ValsWithinInversionWindow); // This is the Input to the SeismicFaciesInversion code. Since we are only dealing with one trace, this always passes the same values.
        }

        public int getX()
        {
            return 0;
        }

        public int getY()
        {
            return 0;
        }

        public boolean rewind()
        {
            gotTrace = false;
            return true;
        }
    }
    
    
    /**
     * FaciesTrendInterface class
     */
    private class MMFaciesTrend implements FaciesTrendInterface
    {
        private FaciesTrend[] trends;
        
        public MMFaciesTrend(FaciesTrend[] trends)
        {
            this.trends = trends;
        }
        
        public FaciesTrend[] getNewTrends(int X, int Y)
        {
            return trends;
        }
        
        public int getNumberOfFacies()
        {
            return trends.length;
        }
        
        public boolean isFaciesOrderable(int i)
        {
            return trends[i].makeOrderable;
        }
        
        public void setInitialWeights(int i, double weight)
        {
            trends[i].initialWeight = weight;
        }
    }
 
    
    /**
     * InversionReceiver class
     */
    private class MMInversionReceiver implements InversionReceiver
    {
        // These variables are used to store the output values so that they can be printed out later.
        float[] vp, vs, rho;
        float[][] probs;
        byte[] labels;
        boolean success;
        
        public void takeProperties(int x, int y, float[] vp, float[] vs, float[] rho, boolean success)
        {
            this.vp = vp;
            this.vs = vs;
            this.rho = rho;
            this.success = success;
        }
        
        public void takeProbabilities(int x, int y, float[][] probs, boolean success)
        {
            this.probs = probs;
        }
        
        public void takeLabels(int x, int y, byte[] labels)
        {
            this.labels = labels;
        }
    }
    
    
    /**
     * Just a couple of conveniece methods
     */
    static public float[] toFloatArray(double[] in)
    {
        float[] out = new float[in.length];
        for (int loop = 0; loop < in.length; loop++)
        {
            out[loop] = (float)in[loop];
        }
        return out;
    }
    
    static public double max(double[] a)
    {
        int length = a.length;
        double max = Double.NEGATIVE_INFINITY;

        for (int loop = 0; loop < length; loop++)
        {
            max = Math.max(a[loop], max);
        }
        return max;
    }
}
