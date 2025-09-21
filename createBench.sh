#!/bin/bash

for j in {15..32..2}; do
  python3 tsp.py ${j} ${j}.mps
done
