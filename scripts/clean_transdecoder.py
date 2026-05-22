#!/usr/bin/env python3
import argparse

def main(input_gtf,output_gtf,min_score):
  output=open(output_gtf,"w")
  for line in open(input_gtf):
    score=line.split("score=")[-1][:-3]
    if score=="" or float(score)>=min_score:# and "complete" in line:
      output.write(line)
  output.close()    

if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument('input_gtf')
    parser.add_argument('output_gtf')
    parser.add_argument('min_score',type=float)
    args = parser.parse_args()
    main(args.input_gtf,args.output_gtf,args.min_score)
