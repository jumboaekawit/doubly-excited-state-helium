//
// Created by Jumbo on 25/8/2561.
//

#ifndef HELIUM_ENCODEINT_H
#define HELIUM_ENCODEINT_H

#include <string>
#include <fstream>
using namespace std;

class EncodeInt
{
public:
	EncodeInt(string &&filename);
	~EncodeInt();

	unsigned int nDuplicate;
	int LastNum;
	bool FirstAdd;
	void add(int NewNum);
	ofstream ofs;
};


#endif //HELIUM_ENCODEINT_H
