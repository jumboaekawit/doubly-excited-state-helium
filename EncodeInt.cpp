//
// Created by Jumbo on 25/8/2561.
//

#include "EncodeInt.h"
#include <string>
#include <fstream>
using namespace std;


EncodeInt::EncodeInt(string &&filename) {
	nDuplicate=0;
	ofs.open(filename);
	FirstAdd=true;
}

EncodeInt::~EncodeInt() {
	if (nDuplicate > 0)
		ofs << 'x' << nDuplicate+1;
	ofs.close();
}

void EncodeInt::add(int NewNum) {
	if(FirstAdd) {
		ofs << NewNum;
		LastNum = NewNum;
		FirstAdd=false;
	}
	else {
		if (NewNum == LastNum)
			++nDuplicate;
		else {
			if (nDuplicate > 0) //write how many duplication there is
				ofs << 'x' << nDuplicate+1;
			//write new number
			ofs << ' ' << NewNum - LastNum;
			LastNum = NewNum;
			nDuplicate = 0;
		}
	}
}
