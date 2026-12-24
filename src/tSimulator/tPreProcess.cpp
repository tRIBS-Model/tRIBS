/*******************************************************************************
 * TIN-based Real-time Integrated Basin Simulator (tRIBS)
 * Distributed Hydrologic Model
 *
 * Copyright (c) tRIBS Developers
 *
 * See LICENSE file in the project root for full license information.
 ******************************************************************************/

/***************************************************************************
**
**  tPreProcess.cpp:  Function file for tPreProcess Class
**
***************************************************************************/

#include "src/Headers/globalIO.h"
#include "src/tSimulator/tPreProcess.h"

//=========================================================================
//
//
//                  Section 1: tPreProcess Constructor/Destructor
//
//
//=========================================================================

tPreProcess::tPreProcess()
{

}

tPreProcess::tPreProcess(tInputFile &infile) {
	CheckInputFile(infile);
}

tPreProcess::~tPreProcess() 
{
	Cout<<"tPreProcess Object has been destroyed..."<<endl;
}

//=========================================================================
//
//
//                  Section 2: tPreProcess Functions
//
//
//=========================================================================


/***************************************************************************
**
** tPreProcess::CheckInputFile() Function
**
** Function calls the input parameters in the *.in file and checks that
** each is there and has valid type of input (double, int, string). It
** calls functions in tInputFile for reading. No additional checks made
** to ensure pathnames are correct or data is valid. 
**
** NOTE: Upon adding new keywords to an *.in file, this function must be
** updated to reflect the changes.
**
** A partition-only run (PARALLELMODE 2) builds just the mesh and stream
** network, so only the keywords and files those steps read are checked;
** the hydrologic inputs (soils, land use, groundwater, forcing, outputs,
** restart) may be omitted or point to files that do not exist.
**
***************************************************************************/
void tPreProcess::CheckInputFile(tInputFile &infile) 
{
	double tempVariable = 0.0;
	int optmesh, optrain, optrock, optmet;

	int optres;// JECR 2015
	int optsoil;// JorgeGiuseppe 2015

	// SKY2008Snow from AJR2007
	int optradshelt; //, optwindshelt;

	int optgw;
   int optpar, optgraph, optrest, optv;
	char tempString[kName];

	// SKYnGM2008LU: added by AJR 2007
	int optlu;

	// SKYnGM2008LU
	int optluinterp;

	int optevapotrans = 0;

	// Commented out several items for compatibility of existing data sets -VIVA //WR reverted 08282023

	// PARALLELMODE: 0 = serial, 1 = parallel, 2 = partition-only (build and
	// write the .reach graphfile, print statistics, and exit). Read first so
	// partition-only runs can skip the inputs only the simulation needs.
	optpar = 0;
	optpar = IterReadItem(infile, optpar, "PARALLELMODE");
	bool partitionOnly = (optpar == 2);

    // BEGIN Move tControl Arguments to .in file WR 08282023
    IterReadItem(infile, tempVariable,"OPTGROUNDWATER"); //   Cout<<"\t-G    Run groundwater model"<<endl;
    IterReadItem(infile, tempVariable,"OPTSPATIAL"); //  Cout<<"\t-R    Write intermediate states (spatial output)"<<endl;
    // END
	IterReadItem(infile, tempString,"STARTDATE");     //Run and time parameters
	IterReadItem(infile, tempVariable,"RUNTIME");
	IterReadItem(infile, tempVariable,"TIMESTEP");
	IterReadItem(infile, tempVariable,"GWSTEP");
	IterReadItem(infile, tempVariable,"METSTEP");
	IterReadItem(infile, tempVariable,"RAININTRVL");
	IterReadItem(infile, tempVariable,"OPINTRVL");
	IterReadItem(infile, tempVariable,"SPOPINTRVL");
	IterReadItem(infile, tempVariable,"INTSTORMMAX");
	//IterReadItem(infile, tempVariable,"RAINSEARCH");
	if (!partitionOnly)
		IterReadItem(infile, tempVariable, "TLINKE");
	if (!infile.IsItemIn("HILLVELMINFLOW") && infile.IsItemIn("BASEFLOW"))
		IterReadItem(infile, tempVariable,"BASEFLOW");       // pre-6.1.0 name of HILLVELMINFLOW
	else
		IterReadItem(infile, tempVariable,"HILLVELMINFLOW"); //Flow parameters
	IterReadItem(infile, tempVariable,"KINEMVELCOEF");
	IterReadItem(infile, tempVariable,"FLOWEXP");
	IterReadItem(infile, tempVariable,"CHANNELROUGHNESS");
	
	tempVariable = IterReadItem(infile,tempVariable,"CHANNELWIDTHCOEFF");
	if (tempVariable <= 0) {
		IterReadItem(infile,tempVariable,"CHANNELWIDTH");
	}
	else {
		IterReadItem(infile, tempVariable,"CHANNELWIDTHEXPNT");
		IterReadItem(infile, tempString,  "CHANNELWIDTHFILE");
		IterReadItem(infile, tempVariable,"WIDTHINTERPOLATION");
	}
	
	optmesh=optrain=optrock=optmet=optgw=0; //Int
  	optgraph=optrest=0;

	optres=0; // JECR 2015
	optsoil=0; // JorgeGiuseppe 2015
	optlu=0;

	if (!partitionOnly) {
		optevapotrans = IterReadItem(infile, optevapotrans, "OPTEVAPOTRANS");   //Options
		IterReadItem(infile, tempVariable,"OPTINTERCEPT");
		IterReadItem(infile, tempVariable,"GFLUXOPTION");
		//IterReadItem(infile, tempVariable,"OPTRUNON");

		// SKY2008Snow from AJR2007
		int optsnow = 0;
		optsnow = IterReadItem(infile, optsnow, "OPTSNOW");
		// Pan evaporation reads no weather data, which the snow module needs (SWE became NaN)
		if (optsnow != 0 && optevapotrans == 2) {
			cerr<<"\nOPTSNOW = 1 cannot be used with OPTEVAPOTRANS = 2 (pan evaporation): the snow module "
				<<"needs\nweather data that pan runs do not read. Use OPTEVAPOTRANS = 1 or OPTSNOW = 0. Exiting."<<endl;
			exit(1);
		}
		IterReadItem(infile, tempVariable,"OPTRADSHELT");

		optrain  = IterReadItem(infile, optrain, "RAINSOURCE");
		optmet   = IterReadItem(infile, optmet,  "METDATAOPTION");

		// SKYnGM2008LU: added by AJR 2007
		optlu = IterReadItem(infile,optlu, "OPTLANDUSE");

		// SKYnGM2008LU
		if (optlu == 1) {
			optluinterp = IterReadItem(infile,optluinterp, "OPTLUINTERP");
		}

		optrock  = IterReadItem(infile, optrock ,"OPTBEDROCK");
		//optgw    = IterReadItem(infile, optgw,   "OPTGWFILE");

		optsoil = IterReadItem(infile, tempVariable,"OPTSOILTYPE"); // JorgeGiuseppe 2015
	}

	optmesh  = IterReadItem(infile, optmesh, "OPTMESHINPUT");
	optres = IterReadItem(infile, tempVariable,"OPTRESERVOIR"); // JECR 2015

	if (optmesh == 1) {
		IterReadItem(infile, tempString,  "INPUTDATAFILE");
	}
	else if (optmesh == 2) {
		IterReadItem   (infile, tempString,"POINTFILENAME");
		CheckFileExists(tempString,"POINTFILENAME");
	}
	else if (optmesh == 3) {
		IterReadItem(infile, tempString,"ARCINFOFILENAME");
	}
	
	/****************** Start of modifications by JECR 2015 *********************/
	if (optres == 1) {	
		IterReadItem   (infile, tempString,"RESPOLYGONID");	//Reservoir polygon ID
		CheckFileExists(tempString,"RESPOLYGONID");

		IterReadItem   (infile, tempString,"RESDATA");    //Reservoir parameters
		CheckFileExists(tempString,"RESDATA");
	}

	// Inputs read only by the hydrologic simulation (Parts 4+). A
	// partition-only run never opens them, so they need not exist.
	if (!partitionOnly) {
		if (optsoil == 1) {	 //JorgeGiuseppe2015
			IterReadItem   (infile, tempString,"SCGRID");    //File with soil grid paths
			CheckFileExists(tempString,"SCGRID");	
		}
	
		/******************** End of modifications by JECR 2015 *********************/ 

		IterReadItem   (infile, tempString,"SOILTABLENAME");    //Watershed grids
		CheckFileExists(tempString,"SOILTABLENAME"); 
	
		IterReadItem   (infile, tempString,"SOILMAPNAME");
		CheckFileExists(tempString,"SOILMAPNAME");
	
		IterReadItem   (infile, tempString,"LANDTABLENAME");
		CheckFileExists(tempString,"LANDTABLENAME");
	
		IterReadItem   (infile, tempString,"LANDMAPNAME");
		CheckFileExists(tempString,"LANDMAPNAME");
	
		if (!optgw) {
			IterReadItem   (infile, tempString,"GWATERFILE");   //Groundwater: input as grid
			CheckFileExists(tempString,"GWATERFILE");
		}

		// SKY2008Snow from AJR2007
		optradshelt  = IterReadItem(infile, optradshelt ,"OPTRADSHELT");
		if (optradshelt){
			IterReadItem(infile,tempString,"DEMFILE");
			CheckFileExists(tempString,"DEMFILE");
		}

		if (optrain == 1) {                //Rainfall data
			IterReadItem(infile, tempString,"RAINFILE");
			IterReadItem(infile, tempString,"RAINEXTENSION");
			IterReadItem(infile, tempVariable,"RAINDISTRIBUTION");
		}
		else if (optrain == 2) {
			IterReadItem   (infile, tempString,"GAUGESTATIONS");
			CheckFileExists(tempString,"GAUGESTATIONS");
			IterReadItem   (infile, tempVariable,"RAINDISTRIBUTION");
		}
	
		if (optrock == 0) {                                  //Bedrock data
			IterReadItem(infile,tempVariable,"DEPTHTOBEDROCK");
		}
		else if (optrock == 1) {
			IterReadItem   (infile, tempString,"BEDROCKFILE");
			CheckFileExists(tempString,"BEDROCKFILE");
		}
	
		if (optmet == 1) {                                          //Meteorological data
			IterReadItem   (infile, tempString,"HYDROMETSTATIONS");
			CheckFileExists(tempString,"HYDROMETSTATIONS");
		}
		else if (optmet == 2) {
			IterReadItem   (infile, tempString,"HYDROMETGRID");
			CheckFileExists(tempString,"HYDROMETGRID");
		}

		if (optevapotrans != 0) {
			IterReadItem(infile, tempVariable, "CENTROIDLAT");
			IterReadItem(infile, tempVariable, "CENTROIDLONG");
			IterReadItem(infile, tempVariable, "UTCOFFSET");
		}

		if (optlu == 1 || optlu == 2) {
			IterReadItem(infile, tempString, "LUGRID");
			CheckFileExists(tempString, "LUGRID");
		}

		// SKY2008Snow from AJR2007
		IterReadItem(infile,tempString,"TEMPLAPSE"); //Lapse rates
		IterReadItem(infile,tempString,"PRECLAPSE");
		IterReadItem(infile,tempVariable,"HILLALBOPT");
	}



	IterReadItem(infile, tempString,"OUTFILENAME");        //Output
#ifndef PARALLEL_TRIBS
	CheckPathNameCorrect(tempString, "OUTFILENAME");
#endif
	
	
	// Simulation outputs and restart are not produced by a partition-only run
	if (!partitionOnly) {
		IterReadItem(infile, tempString,"NODEOUTPUTLIST");
		IterReadItem(infile, tempString,"HYDRONODELIST");
		IterReadItem(infile, tempString,"OUTLETNODELIST");

	   // Restart options
	   optrest = IterReadItem(infile, optrest, "RESTARTMODE");
	   if (optrest > 0) {
	     IterReadItem(infile, tempString, "RESTARTDIR");
	     IterReadItem(infile, tempString, "RESTARTFILE");
	     if (optrest == 1 || optrest == 3) {
	       IterReadItem(infile, tempVariable, "RESTARTINTRVL");
	     }
	   }
	}

   // Parallel and graph file options (PARALLELMODE was read at the top)
   if (optpar > 0) {
     optgraph = IterReadItem(infile, optgraph, "GRAPHOPTION");
     if (optgraph < 0 || optgraph > 2) {
       cerr<<"\nGRAPHOPTION must be 0 (SF), 1 (SSF), or 2 (SSFH). Exiting."<<endl;
       exit(1);
     }
     // GRAPHFILE is optional: when absent or blank, the partition graphfile
     // path is derived from OUTFILENAME as <basename>_<method>_<np>nodes.reach
   }

   // NUMPARTITIONS sets the partition count for a partition-only run, so the
   // graphfile can be built without launching that many MPI processes. The
   // serial binary has no process count to fall back on, so it is required
   // there; tRIBSpar falls back to the MPI process count.
   if (partitionOnly) {
     if (infile.IsItemIn("NUMPARTITIONS")) {
       int nparts = 0;
       nparts = IterReadItem(infile, nparts, "NUMPARTITIONS");
       if (nparts < 1) {
         cerr<<"\nNUMPARTITIONS must be at least 1. Exiting."<<endl;
         exit(1);
       }
     }
     else {
#ifdef PARALLEL_TRIBS
       Cout<<"\nWarning: NUMPARTITIONS is not set, so the partition count is "
           <<"taken from the\nMPI process count (mpirun -np). Set NUMPARTITIONS "
           <<"to build the graphfile\nwithout launching that many processes."
           <<endl;
#else
       cerr<<"\nPARALLELMODE = 2 (partition-only) requires NUMPARTITIONS keyword, the "
           <<"number of\npartitions to build, when run with the serial binary. "
           <<"Exiting."<<endl;
       exit(1);
#endif
     }
   }

	Cout<<"\nInput File Keywords Checked..."<<endl<<flush;
	return;
}

/***************************************************************************
**
** tPreProcess::CheckFileExists() Function
**
** Function to check if referenced pathname of file in the string KEYWORDS
** exists in the indicated location. No checking performed of file validity
** or structure, just the presence. 
**
***************************************************************************/
void tPreProcess::CheckFileExists(char* filename, const char* keyword)
{
	ifstream readFile(filename);
	if (!readFile) {
		cerr<<"\nFile '"<<filename<<"' for parameter '"<<keyword<<"' not found. Exiting."<<endl;
		exit(1);
	}
	return;
}

/***************************************************************************
**
** tPreProcess::CheckPathNameCorrect() Function
**
** Function to check the validity if referenced pathname 
**
***************************************************************************/
void tPreProcess::CheckPathNameCorrect(char* filename, const char* keyword)
{
	char bname[kName];
	char zero[] = "0";
	snprintf(bname, sizeof(bname), "%s%s", filename, zero);

	ofstream testFile(bname);
	if (!testFile) {
		cerr<<"\nOutput path '"<<filename<<"' for parameter '"<<keyword<<"' is not writable. Exiting."<<endl;
		exit(1);
	}
	testFile.close();
	remove(bname);
	return;
}

/***************************************************************************
**
** tPreProcess::IterReadItem() Functions
**
** Function to check if a parameter 'itemCode' exists in the input file
** No checking performed of file validity or structure, just the presence
**
***************************************************************************/
double tPreProcess::IterReadItem(tInputFile &infile, double datType,
								 const char *itemCode)
{
	datType = infile.ReadItem(datType, itemCode);
	Cout<<"Parameter =   "<<itemCode<<"\t\t\t"<<datType<<endl;
	if (datType < -999000.) {
		cerr<<"\nRequired parameter '"<<itemCode<<"' is missing or invalid in the input file. Exiting."<<endl;
		exit(1);
	}
	return datType;
}

/***************************************************************************
**
** tPreProcess::IterReadItem() Functions
**
** Function to check if a parameter 'itemCode' exists in the input file
** No checking performed of file validity or structure, just the presence
**
***************************************************************************/
int tPreProcess::IterReadItem(tInputFile &infile, int datType,
							  const char *itemCode)
{
	datType = infile.ReadItem(datType, itemCode);
	Cout<<"Parameter =   "<<itemCode<<"\t\t\t"<<datType<<endl;
	if (datType == -9999) {
		cerr<<"\nRequired parameter '"<<itemCode<<"' is missing or invalid in the input file. Exiting."<<endl;
		exit(1);
	}
	return datType;
}

/***************************************************************************
**
** tPreProcess::IterReadItem() Functions
**
** Function to check if a parameter 'itemCode' exists in the input file
** No checking performed of file validity or structure, just the presence
**
***************************************************************************/
void tPreProcess::IterReadItem(tInputFile &infile, char * theString,
							   const char *itemCode)
{
	char errr[] = "-999";
	infile.ReadItem(theString, itemCode);
	Cout<<"Parameter =   "<<itemCode<<"\t\t\t"<<theString<<endl;
	if (!strcmp(theString, errr)) {
		cerr<<"\nRequired parameter '"<<itemCode<<"' is missing or invalid in the input file. Exiting."<<endl;
		exit(1);
	}
	return;
}

//=========================================================================
//
//
//                    End of tPreProcess.cpp
//
//
//=========================================================================
