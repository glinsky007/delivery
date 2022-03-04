/*************************************************************************
This program module Copyright (C) 2010, CSIRO and is licensed
under the following License.

Copyright (C) 2010, CSIRO. All rights reserved.

Redistribution and use in source and binary forms, with or without
modification, to any parties other than legitimate licencees of this
software, is not permitted.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS
"AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT
LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR
A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT
OWNER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL,
SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT
LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE,
DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY
THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
(INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.

*********************************************************************/
package au.csiro.JamesGunning.seismicfaciesinverter;
import java.io.*;
import java.util.*;

public final class SuUtil
{
  public static final int HDRBYTES = 240;
  public static final int SU_NFLTS = 32768;  // Arbitrary limit on data array size
  public static final int CHARPACK = 101;    // from segy.h:  The following refer to the trid field in segy.h		
  public static final int SHORTPACK= 102;    // CHARPACK represents byte packed seismic data from supack1	
                                             //  SHORTPACK represents 2 byte packed seismic data from supack2	
  public static final int SU_NKEYS = 80;     // number of key words in headers

  /**
	 Error handlers
  */
  public static void die_err(String mesg)
  {
	System.err.println(mesg);
	System.exit(0);
  }
  /**
	 Error handler that prints warnings to  System.err
	 
	 @param mesg
	 Spiel to user on exit
  */
  public static void warn(String mesg)
  {
	System.err.println(mesg);
  }
  


  public static class SuReader
  {
	RandomAccessFile _fp;         /* RA file from which traces are coming */
	long itr;	                  /* number of traces read	 */
	int nsfirst;        	      /* ns = no. samples from 1st header	 */
	short bytesper;               /* bytes per datum		 */
	int nsegy; 		              /* segy bytes from nsfirst	 */
	int ntr; 
	boolean fixed_length = true;
	boolean started = false;

	public SuReader(RandomAccessFile fp)
	{
	  int databytes;               /* bytes from nsfirst	*/
	  
	  _fp = fp;
	  itr = 0;
	  ntr = -1;
	}

	int fgettr(SuSegyFormat tp)
	{
	  int nread=0;
	  if (!started)
	   {
		 started = true;
		 /* Get the header */	
		 try 
		   {
			 nread = _fp.read(tp.hdr_bytes,0,SuUtil.HDRBYTES);
		   } catch (IOException  e) {SuUtil.die_err("I/O exception on first header read");}    
		 
		 if (nread<=0)
		   {
			 return 0; /* no traces; trap in mains */
		   }
		 else 
		   {
			 if (nread != SuUtil.HDRBYTES)
			   SuUtil.die_err("Bad first header");
		   }		
		 
		 /* Have the header, now for the data */
		 
		 nsfirst = tp.get_short("ns");
		 if (nsfirst > SuUtil.SU_NFLTS)
		   SuUtil.die_err("Unable to handle " + nsfirst + " > " + 
						  SuUtil.SU_NFLTS + " samples per trace");
		 
		 switch (tp.get_short("trid")) 
		   {
		   case SuUtil.CHARPACK:
			 bytesper = 2; break;
		   case SuUtil.SHORTPACK:
			 bytesper = 4; break;
		   default:
			 bytesper = 4; break;
		   }
		 
		 int databytes = bytesper * tp.get_short("ns");
		 
		 nsegy = SuUtil.HDRBYTES + databytes;
	  
		 /* Inconvenient to bump nread here; do it in the switch */
		 nread = dataread(tp, fixed_length);
	  
		 switch (nread) 
		   {
		   case 0:   SuUtil.die_err("No data on first trace");
		   default:  
			 {
			   if (nread != databytes)
				 {
				   SuUtil.die_err("fgettr_internal: First trace: read only " + nread + " bytes of " +  databytes);
				 }
			   else nread += SuUtil.HDRBYTES;
			 }
			 // since this is a file, assuming constant ns, compute ntr
			 try 
			   {
				 long filelength = _fp.length();
				 ntr = (int)((_fp.length())/((long) nsegy));							   
			   } catch (IOException  e) {SuUtil.die_err("fgettr_internal: cannot get file length");}
		   }
	   }
	 else
	   {
		 /* Not first read */
		 try 
		   {
			 nread = _fp.read(tp.hdr_bytes, 0, SuUtil.HDRBYTES);
		   } catch (IOException  e) {SuUtil.die_err("fgettr_internal: I/O exception on non-first header read");}		  
		 switch (nread)
		   {
		   case -1: 
			 return 0; /* finished */
		   default:  
			 if (nread != SuUtil.HDRBYTES)
			   SuUtil.die_err("fgettr_internal: On trace " + ((itr)+1) + " read " + nread + " bytes, expected "
									  + SuUtil.HDRBYTES + " bytes");
		   }
		
		 nread += dataread(tp, fixed_length);

		 if (fixed_length && (tp.get_short("ns") != nsfirst))
		   {
			 SuUtil.die_err("fgettr_internal: On trace " +  ((itr)+1) +
							", number of samples in header " + tp.get_short("ns") +
							" differs from number for first trace " + nsfirst); 
		   }
	   }
	 itr++;

	 return nread;
	}


	/**
	   Read data into appropriate fields of SuSegyFormat tp, using file
	   info embedded in FileInSegyInfo
	*/
	private int dataread(SuSegyFormat tp, boolean fixed_length)
	{
	  int nsread = fixed_length ? nsfirst : tp.get_short("ns");
	  int databytes = bytesper*nsread;
	  int nread=0;
	  
	  try 
		{
		  nread =  _fp.read(tp.data_bytes,0,databytes);
		} catch (IOException  e) {SuUtil.die_err("I/O exception on first header read");}	
	  
	  if ((nread > 0) && (nread != databytes))
		{
		  SuUtil.die_err("On trace " + (itr+1) + ", tried to read " + databytes + 
								 " bytes, read " + nread + " bytes ");
		}
	  return(nread);
	}
  }

  /** 
	  class to hold & interogate SU formats
  */
  public static class SuSegyFormat
  {
	protected byte[] hdr_bytes;     // HDRBYTES  (240)
	protected byte[] data_bytes;    // SU_NFLTS  (32768); Arbitrary limit on data array size
	  
	/**
	   A hashmap of all header fields created with
	   <em>setupHeaderMap()</em> (private) at each object instantiation.
	   It is always available for checking validity of keywords etc.
	   The <b>key</b> is the header field name (String), and the
	   <b>values</b> are instances of <b>SuHeaderEntry</b> (header name
	   (String), SuHeadTypes, byte_location) 
	*/
	public HashMap headerMap=null;  // if you want to do smart stuff with this
	  
	/**
	   Constructor allocs room for header and data using constants as
	   per seismic constants 
	*/
	public SuSegyFormat()
	{
	  hdr_bytes = new byte[SuUtil.HDRBYTES];
	  data_bytes = new byte[4 * SuUtil.SU_NFLTS];
	  setupHeaderMap();
	}
	// functions to interrogate data
	  
	/**
	   Get the ith data entry as a float from the raw data array in bytes
	   @param
	   i, the position in the float array
	   @return
	   A float corresponding to position i int the data array, cast from the 
	   4 corresponding  big-endian bytes
	*/
	public float get_data_value(int i) 
	{
	  if (i<0 || i>= SuUtil.SU_NFLTS) 
		throw new IllegalArgumentException(
										   "indx i must be less than SU_NFLTS in SuSegyFormat.get_data_value");
	  else
		return Util.typecastToFloat(data_bytes,4*i);
	} 	
	  
	/**
	   Convert the bytes read into from the data part of the traces to a
	   float array if required
		 
	   @return
	   An array of floats of size this.get_short("ns") representing the data 
	*/	 
	  
	public float[] get_data_array() 
	{
	  int i,ib,n;
		
	  n = this.get_short("ns");
	  if (n<1) 
		{
		  throw new IllegalArgumentException(
											 "ns zero or less in SuSegyFormat.get_data_array");		
		}	
	  float[] data_floats = new float[n];
	  for (i=0,ib=0;i<n;i++,ib+=4) 
		{
		  data_floats[i] = Util.typecastToFloat(data_bytes,ib);
		}
	  return data_floats;
	}
	  
	  
	/**
	   Writes the supplied value into the data part of the trace.
	   The data is dumped for indices i=0...n-1
		 
	   @param data = array of floats.
	*/
	  
	public void fill_data_array(float value) 
	{
	  int i,ib,n;

	  n = (int)this.get_short("ns");
	  if (n<1) 
		{
		  throw new IllegalArgumentException("ns zero or less in SuSegyFormat.set_data_array");		
		}	
	  for (i=0,ib=0; i<n; i++,ib+=4) 
		{
		  Util.typecastFloatToBytes(value,data_bytes,ib);
		}
	}

	/**
	   Convert the float array into bytes in the data part of the trace,
	   with no offsets. Virtually a data dump. The data is dumped
	   for indices i=0...n, with n = min(ns,data.length) (ns = no. samples
	   in trace)
	 
	   @param data = array of floats.
	*/
	 
	public void set_data_array(float data[]) 
	{
	  int i,ib,n;

	  n = Math.min((int)this.get_short("ns"),data.length);
	  if (n<1) 
		{
		  throw new IllegalArgumentException("ns zero or less in SuSegyFormat.set_data_array");		
		}	
	  for (i=0,ib=0; i<n; i++,ib+=4) 
		{
		  Util.typecastFloatToBytes(data[i],data_bytes,ib);
		}
	}

	/**
	   Zero all the trace data values.
	*/
	public void zero_data_array() 
	{
	  java.util.Arrays.fill(data_bytes,(byte)0);
	}

	/**
	   Dump the the float into 4 bytes in the data part of the trace,
	   at the stated float index i (i.e. byte index 4i)
	 
	   @param f float value to dump into trace
	   @param i index at which to write it
		 
	*/
	public void set_data_value(float f, int i) 
	{
	  int ib=4*i;
		
	  if (i<0 || (i >= this.get_short("ns")))
		{
		  throw new IllegalArgumentException("index too low or high in SuSegyFormat.set_data_value");		
		}
		
	  Util.typecastFloatToBytes(f,data_bytes,ib);
	}
	  
	  
	  
	/** 
		<p> Function to set up a hashMap for all header fields, which can be
		used to simply iterate over them in programs like SuRange. Note
		that the hashMap screws up the natural order of the header fields
		so a collection generated by headerMap.values() will produce
		a sensible Iterator, but not in natural order.</p>
	*/

	private void setupHeaderMap()
	{
	  // Set up a hashMap for all header fields 
	  // ensure initialCapacity*loadFactor > SuUtil.SU_NKEYS
	  // default initialCapacity = 0.75
	  headerMap = new HashMap(1+(int)((float)SuUtil.SU_NKEYS/0.75));


	  headerMap.put("tracl", new SuHeaderEntry("tracl",SuHeadTypes.int_type,0));
	  headerMap.put("tracr", new SuHeaderEntry("tracr",SuHeadTypes.int_type,4));
	  headerMap.put("fldr", new SuHeaderEntry("fldr",SuHeadTypes.int_type,8));
	  headerMap.put("tracf", new SuHeaderEntry("tracf",SuHeadTypes.int_type,12));
	  headerMap.put("ep", new SuHeaderEntry("ep",SuHeadTypes.int_type,16));
	  headerMap.put("cdp", new SuHeaderEntry("cdp",SuHeadTypes.int_type,20));
	  headerMap.put("cdpt", new SuHeaderEntry("cdpt",SuHeadTypes.int_type,24));
	  headerMap.put("trid", new SuHeaderEntry("trid",SuHeadTypes.short_type,28));
	  headerMap.put("nvs", new SuHeaderEntry("nvs",SuHeadTypes.short_type,30));
	  headerMap.put("nhs", new SuHeaderEntry("nhs",SuHeadTypes.short_type,32));
	  headerMap.put("duse", new SuHeaderEntry("duse",SuHeadTypes.short_type,34));
	  headerMap.put("offset", new SuHeaderEntry("offset",SuHeadTypes.int_type,36));
	  headerMap.put("gelev", new SuHeaderEntry("gelev",SuHeadTypes.int_type,40));
	  headerMap.put("selev", new SuHeaderEntry("selev",SuHeadTypes.int_type,44));
	  headerMap.put("sdepth", new SuHeaderEntry("sdepth",SuHeadTypes.int_type,48));
	  headerMap.put("gdel", new SuHeaderEntry("gdel",SuHeadTypes.int_type,52));
	  headerMap.put("sdel", new SuHeaderEntry("sdel",SuHeadTypes.int_type,56));
	  headerMap.put("swdep", new SuHeaderEntry("swdep",SuHeadTypes.int_type,60));
	  headerMap.put("gwdep", new SuHeaderEntry("gwdep",SuHeadTypes.int_type,64));
	  headerMap.put("scalel", new SuHeaderEntry("scalel",SuHeadTypes.short_type,68));
	  headerMap.put("scalco", new SuHeaderEntry("scalco",SuHeadTypes.short_type,70));
	  headerMap.put("sx", new SuHeaderEntry("sx",SuHeadTypes.int_type,72));
	  headerMap.put("sy", new SuHeaderEntry("sy",SuHeadTypes.int_type,76));
	  headerMap.put("gx", new SuHeaderEntry("gx",SuHeadTypes.int_type,80));
	  headerMap.put("gy", new SuHeaderEntry("gy",SuHeadTypes.int_type,84));
	  headerMap.put("counit", new SuHeaderEntry("counit",SuHeadTypes.short_type,88));
	  headerMap.put("wevel", new SuHeaderEntry("wevel",SuHeadTypes.short_type,90));
	  headerMap.put("swevel", new SuHeaderEntry("swevel",SuHeadTypes.short_type,92));
	  headerMap.put("sut", new SuHeaderEntry("sut",SuHeadTypes.short_type,94));
	  headerMap.put("gut", new SuHeaderEntry("gut",SuHeadTypes.short_type,96));
	  headerMap.put("sstat", new SuHeaderEntry("sstat",SuHeadTypes.short_type,98));
	  headerMap.put("gstat", new SuHeaderEntry("gstat",SuHeadTypes.short_type,100));
	  headerMap.put("tstat", new SuHeaderEntry("tstat",SuHeadTypes.short_type,102));
	  headerMap.put("laga", new SuHeaderEntry("laga",SuHeadTypes.short_type,104));
	  headerMap.put("lagb", new SuHeaderEntry("lagb",SuHeadTypes.short_type,106));
	  headerMap.put("delrt", new SuHeaderEntry("delrt",SuHeadTypes.short_type,108));
	  headerMap.put("muts", new SuHeaderEntry("muts",SuHeadTypes.short_type,110));
	  headerMap.put("mute", new SuHeaderEntry("mute",SuHeadTypes.short_type,112));
	  headerMap.put("ns", new SuHeaderEntry("ns",SuHeadTypes.short_type,114));
	  headerMap.put("dt", new SuHeaderEntry("dt",SuHeadTypes.short_type,116));
	  headerMap.put("gain", new SuHeaderEntry("gain",SuHeadTypes.short_type,118));
	  headerMap.put("igc", new SuHeaderEntry("igc",SuHeadTypes.short_type,120));
	  headerMap.put("igi", new SuHeaderEntry("igi",SuHeadTypes.short_type,122));
	  headerMap.put("corr", new SuHeaderEntry("corr",SuHeadTypes.short_type,124));
	  headerMap.put("sfs", new SuHeaderEntry("sfs",SuHeadTypes.short_type,126));
	  headerMap.put("sfe", new SuHeaderEntry("sfe",SuHeadTypes.short_type,128));
	  headerMap.put("slen", new SuHeaderEntry("slen",SuHeadTypes.short_type,130));
	  headerMap.put("styp", new SuHeaderEntry("styp",SuHeadTypes.short_type,132));
	  headerMap.put("stas", new SuHeaderEntry("stas",SuHeadTypes.short_type,134));
	  headerMap.put("stae", new SuHeaderEntry("stae",SuHeadTypes.short_type,136));
	  headerMap.put("tatyp", new SuHeaderEntry("tatyp",SuHeadTypes.short_type,138));
	  headerMap.put("afilf", new SuHeaderEntry("afilf",SuHeadTypes.short_type,140));
	  headerMap.put("afils", new SuHeaderEntry("afils",SuHeadTypes.short_type,142));
	  headerMap.put("nofilf", new SuHeaderEntry("nofilf",SuHeadTypes.short_type,144));
	  headerMap.put("nofils", new SuHeaderEntry("nofils",SuHeadTypes.short_type,146));
	  headerMap.put("lcf", new SuHeaderEntry("lcf",SuHeadTypes.short_type,148));
	  headerMap.put("hcf", new SuHeaderEntry("hcf",SuHeadTypes.short_type,150));
	  headerMap.put("lcs", new SuHeaderEntry("lcs",SuHeadTypes.short_type,152));
	  headerMap.put("hcs", new SuHeaderEntry("hcs",SuHeadTypes.short_type,154));
	  headerMap.put("year", new SuHeaderEntry("year",SuHeadTypes.short_type,156));
	  headerMap.put("day", new SuHeaderEntry("day",SuHeadTypes.short_type,158));
	  headerMap.put("hour", new SuHeaderEntry("hour",SuHeadTypes.short_type,160));
	  headerMap.put("minute", new SuHeaderEntry("minute",SuHeadTypes.short_type,162));
	  headerMap.put("sec", new SuHeaderEntry("sec",SuHeadTypes.short_type,164));
	  headerMap.put("timbas", new SuHeaderEntry("timbas",SuHeadTypes.short_type,166));
	  headerMap.put("trwf", new SuHeaderEntry("trwf",SuHeadTypes.short_type,168));
	  headerMap.put("grnors", new SuHeaderEntry("grnors",SuHeadTypes.short_type,170));
	  headerMap.put("grnofr", new SuHeaderEntry("grnofr",SuHeadTypes.short_type,172));
	  headerMap.put("grnlof", new SuHeaderEntry("grnlof",SuHeadTypes.short_type,174));
	  headerMap.put("gaps", new SuHeaderEntry("gaps",SuHeadTypes.short_type,176));
	  headerMap.put("otrav", new SuHeaderEntry("otrav",SuHeadTypes.short_type,178));
	  headerMap.put("d1", new SuHeaderEntry("d1",SuHeadTypes.float_type,180));
	  headerMap.put("f1", new SuHeaderEntry("f1",SuHeadTypes.float_type,184));
	  headerMap.put("d2", new SuHeaderEntry("d2",SuHeadTypes.float_type,188));
	  headerMap.put("f2", new SuHeaderEntry("f2",SuHeadTypes.float_type,192));
	  headerMap.put("ungpow", new SuHeaderEntry("ungpow",SuHeadTypes.float_type,196));
	  headerMap.put("unscale", new SuHeaderEntry("unscale",SuHeadTypes.float_type,200));
	  headerMap.put("ntr", new SuHeaderEntry("ntr",SuHeadTypes.int_type,204));
	  headerMap.put("mark", new SuHeaderEntry("mark",SuHeadTypes.short_type,208));
	  headerMap.put("shortpad", new SuHeaderEntry("shortpad",SuHeadTypes.short_type,210));
	}
	  
	/** 
		Class simulating an enum of storage types in su header (shorts/ints/floats)
	*/
	public class SuHeadTypes
	{
	  public static final short short_type=0;
	  public static final short int_type=1;
	  public static final short float_type=2;	
	}
	  
	/** 
		Class describing header entries in Hashmap values
	*/
	public class SuHeaderEntry
	{
	  /** 
		  keyword name
	  */
	  public String key;
		
	  /** 
		  Keyword storage type
	  */
	  public short type;
	  /** 
		  Byte location of this fields in the su header
	  */
	  public int byte_location;
		
	  SuHeaderEntry(String key, short type, int byte_location)
	  {
		this.key = key;
		this.type = type;
		this.byte_location = byte_location;
	  }
	}
	  
	// generic header field reader (probably inefficient)
	  
	/** 
		Handy get function to retrieve a Short su header word by name.
		  
		@param key   name of header key word, e.g. "ns"
		  
		@return value of field if found, 0 otherwise
	*/
	  
	public short get_short(String key)
	{
	  if (headerMap==null)
		{
		  System.err.println("headerMap has not been initialised!!");
		  return 0;
		}
	  SuHeaderEntry fields = (SuHeaderEntry) headerMap.get(key);
	  if (fields != null) 
		{
		  return Util.typecastToShort(hdr_bytes,fields.byte_location);
		}
	  else 
		{
		  System.err.println("get_short: unknown header key " + key);
		  System.exit(1);
		}
	  return 0;
	}
  
	/** 
		Handy get function to retrieve a Integer su header word by name.

		@param key   name of header key word, e.g. "ns"
	  
		@return value of field if found, 0 otherwise
	*/
	public int get_int(String key)
	{
	  if (headerMap==null)
		{
		  System.err.println("headerMap has not been initialised!!");
		  return 0;
		}
	  SuHeaderEntry fields = (SuHeaderEntry) headerMap.get(key);
	  if (fields != null) 
		{
		  return Util.typecastToInt(hdr_bytes,fields.byte_location);
		}
	  else 
		{
		  System.err.println("get_int; unknown header key " + key);
		  System.exit(1);
		}
	  return 0;
	}

	/** 
		Handy get function to retrieve a Float su header word by name.

		@param key   name of header key word, e.g. "ns"
	  
		@return value of field if found, 0 otherwise
	*/
	public float get_float(String key)
	{
	  if (headerMap==null)
		{
		  System.err.println("headerMap has not been initialised!!");
		  return 0;
		}
	  SuHeaderEntry fields = (SuHeaderEntry) headerMap.get(key);
	  if (fields != null) 
		{
		  return Util.typecastToFloat(hdr_bytes,fields.byte_location);
		}
	  else 
		{
		  System.err.println("get_float: unknown header key " + key);
		  System.exit(1);
		}
	  return 0;
	}

	/** 
		Handy get function to retrieve a general su header word by name, typecast to a float.

		@param key   name of header key word, e.g. "ns"
	  
		@return value of field if found, 0 otherwise
	*/

	public float getAsFloat(String key)
	{
	  if (headerMap==null)
		{
		  System.err.println("headerMap has not been initialised!!");
		  return 0;
		}
	  SuHeaderEntry fields = (SuHeaderEntry) headerMap.get(key);
	  if (fields != null) 
		{
		  switch (fields.type)
			{
			case (SuHeadTypes.short_type):
			  return (float)Util.typecastToShort(hdr_bytes,fields.byte_location);
			case (SuHeadTypes.int_type):
			  return (float)Util.typecastToInt(hdr_bytes,fields.byte_location);
			case (SuHeadTypes.float_type):
			  return Util.typecastToFloat(hdr_bytes,fields.byte_location);
			}
		}
	  else 
		{
		  System.err.println("getAsFloat(): unknown header key " + key);
		  System.exit(1);
		}
	  return 0;
	}

	/** 
		Handy setter function to set a Short su header word by name.

		@param key   name of header key word, e.g. "ns"
		@param value  value to set header key word to.
	  
		@return false if failed, true if success
	*/
	public boolean set(String key, short value)
	{
	  if (headerMap==null)
		{
		  System.err.println("headerMap has not been initialised!!");
		  return false;
		}
	  SuHeaderEntry fields = (SuHeaderEntry) headerMap.get(key);
	  if (fields != null && fields.type == SuHeadTypes.short_type) 
		{
		  Util.typecastShortToBytes(value,hdr_bytes,fields.byte_location);
		  return true;
		}
	  else 
		{
		  System.err.println("unknown or wrong type header key " + key);
		  System.exit(1);
		  return false;
		}
	}

	/** 
		Handy setter function to set a Integer su header word by name.

		@param key   name of header key word, e.g. "tracl"
		@param value  value to set header key word to.
	  
		@return false if failed, true if success
	*/

	public boolean set(String key, int value)
	{
	  if (headerMap==null)
		{
		  System.err.println("headerMap has not been initialised!!");
		  return false;
		}
	  SuHeaderEntry fields = (SuHeaderEntry) headerMap.get(key);
	  if (fields != null && fields.type == SuHeadTypes.int_type) 
		{
		  Util.typecastIntToBytes(value,hdr_bytes,fields.byte_location);
		  return true;
		}
	  else 
		{
		  System.err.println("unknown or wrong type header key " + key);
		  System.exit(1);
		  return false;
		}
	}

	/** 
		Handy setter function to set a Float su header word by name.
		@param key   name of header key word, e.g. "d1"
		@param value  value to set header key word to.
	
		@return false if failed, true if success
	*/
  
	public boolean set(String key, float value)
	{
	  if (headerMap==null)
		{
		  System.err.println("headerMap has not been initialised!!");
		  return false;
		}
	  SuHeaderEntry fields = (SuHeaderEntry) headerMap.get(key);
	  if (fields != null && fields.type == SuHeadTypes.float_type) 
		{
		  Util.typecastFloatToBytes(value,hdr_bytes,fields.byte_location);
		  return true;
		}
	  else 
		{
		  System.err.println("unknown or wrong type header key "+key);
		  System.exit(1);
		  return false;
		}
	}
  }
}