#include "FsiParameters.h"
#include "headersBasic.h"
#include <boost/algorithm/string.hpp>
#include "util.h"
#include "MyTime.h"


extern  MyTime   myTime;
extern  bool     debug;


using namespace std;


FsiParameters::FsiParameters()
{
    STAGGERED_SCHEME_TYPE = 1;
    stepsMax = 1;
    outputFreq = 1;
    beta = 0.1;
    conv_tol = 1.0e-6;
    iterationsMin = 1;
    iterationsMax = 1;

}




FsiParameters::~FsiParameters()
{

}





void FsiParameters::readInput(std::string& fname)
{
    ifstream  infile(fname);

    if(infile.fail())
    {
       cout << " Could not open input file " << endl;
       exit(-1);
    }


    string line;
    vector<string>  stringlist;

    while(getline(infile,line))
    {
        boost::trim(line);

        if( isActiveLine(line) )
        {
            boost::algorithm::split(stringlist, line, boost::is_any_of(":"), boost::token_compress_on);
            for(auto& str: stringlist)  boost::trim(str);

            cout << stringlist[0] << '\t' << stringlist[1] << endl;

            if(stringlist[0] == "predictorType")
            {
                STAGGERED_SCHEME_TYPE = stoi(stringlist[1]);
            }
            else if(stringlist[0] == "forceRelaxation")
            {
                beta = stod(stringlist[1]);
            }
            else if(stringlist[0] == "finalTime")
            {
                timeFinal = stod(stringlist[1]);
            }
            else if(stringlist[0] == "timeStep")
            {
                line = stringlist[1];
                boost::algorithm::split(stringlist, line, boost::is_any_of("\t "), boost::token_compress_on);
                for(auto& str: stringlist)  boost::trim(str);

                myTime.reset();

                if(stringlist.size() == 1)
                {
                    myTime.set( stod(stringlist[0]), stod(stringlist[0]), stod(stringlist[0]) );
                }
                else if(stringlist.size() == 2)
                {
                    myTime.set( stod(stringlist[0]), stod(stringlist[1]), stod(stringlist[0]) );
                }
                else
                {
                    myTime.set( stod(stringlist[0]), stod(stringlist[1]), stod(stringlist[2]) );
                }
            }
            else if(stringlist[0] == "maximumSteps")
            {
                stepsMax = stoi(stringlist[1]);
            }
            else if(stringlist[0] == "minimumIterations")
            {
                iterationsMin = stoi(stringlist[1]);
            }
            else if(stringlist[0] == "maximumIterations")
            {
                iterationsMax = stoi(stringlist[1]);
            }
            else if(stringlist[0] == "tolerance")
            {
                conv_tol = stod(stringlist[1]);
            }
            else if(stringlist[0] == "debug")
            {
                debug = ( stoi(stringlist[1]) == 1);
            }
            else if(stringlist[0] == "outputFrequency")
            {
                outputFreq = stoi(stringlist[1]);
            }
            else
            {
                throw runtime_error("Option not available in FsiParameters::readInput");
            }
        }
    }

    infile.close();

    return;
}



