from offset import generate
if __name__=='__main__':
    jobs=[(w,.1,d,.1) for w in (.22,.24,.27,.28,.29,.30,.32) for d in (.006,.025)]
    generate('N',jobs,'near_failed.csv','near.csv')
