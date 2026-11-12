#ifndef incl_PVDWriter_h
#define incl_PVDWriter_h

#include <fstream>
#include <string>

class PVDWriter
{
    public:
        PVDWriter()
        {};

        PVDWriter(const std::string& filename)
        {
            file.open(filename);
            file << "<?xml version=\"1.0\"?>\n";
            file << "<VTKFile type=\"Collection\" version=\"0.1\">\n";
            file << "  <Collection>\n";
        }
    
        void open(const std::string& filename)
        {
            file.open(filename);
            file << "<?xml version=\"1.0\"?>\n";
            file << "<VTKFile type=\"Collection\" version=\"0.1\">\n";
            file << "  <Collection>\n";
        }

        void AddTimestep(double time, const std::string& vtuFile)
        {
            file << "    <DataSet timestep=\"" << time
                 << "\" group=\"\" part=\"0\" file=\""
                 << vtuFile << "\"/>\n";
        }
    
        ~PVDWriter()
        {
            file << "  </Collection>\n";
            file << "</VTKFile>\n";

            file.close();
        }
    
    private:
        std::ofstream file;
};




#endif




