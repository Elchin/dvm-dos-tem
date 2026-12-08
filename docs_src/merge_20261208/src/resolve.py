import re,sys
FLOOR = ["      // Aboveground litter is only deposited into a fibric layer, so the layer\n",
         "      // must be created even from a trace of litter; but give it a viable\n",
         "      // minimum thickness (see MIN_VIABLE_SHLW_THICK). (WIEMIP4 fire model)\n",
         "      thick = fmax(thick, MIN_VIABLE_SHLW_THICK);\n"]
plan = {"src/Ground.cpp":["combine_floor","ours","union"],
        "src/Soil_Bgc.cpp":["ours"],
        "src/Soil_Env.cpp":["theirs","theirs","ours"],
        "src/Vegetation.cpp":["ours"],
        "src/WildFire.cpp":["ours"]}
for f,rules in plan.items():
    L=open(f).readlines(); out=[]; i=0; k=0
    while i<len(L):
        if L[i].startswith("<<<<<<< "):
            j=i+1; ours=[]; theirs=[]
            while not L[j].startswith("======="): ours.append(L[j]); j+=1
            j+=1
            while not L[j].startswith(">>>>>>> "): theirs.append(L[j]); j+=1
            r=rules[k]; k+=1
            if r=="ours": out+=ours
            elif r=="theirs": out+=theirs
            elif r=="union": out+=ours+["\n"]+theirs
            elif r=="combine_floor": out+=ours+FLOOR
            i=j+1
        else: out.append(L[i]); i+=1
    assert k==len(rules),(f,k)
    open(f,"w").writelines(out); print(f,"resolved",k)
