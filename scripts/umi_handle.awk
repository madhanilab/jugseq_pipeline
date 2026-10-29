BEGIN {
    FS="\t"
}
{
    if (NR%4==1) {
        prev = $0
        next
    }
    if (NR%4==2) {
        split(prev, array, " ");
        split(array[1], arrayb, "[$][!]")
        if(length(arrayb[2]) > 0) {
            print arrayb[1] "$!" $2 SEP arrayb[2]
        } else {print arrayb[1] SEP $2}
        print $1
    }
    else {print $1}
}
END {
}


#https://stackoverflow.com/questions/32481877/what-are-nr-and-fnr-and-what-does-nr-fnr-imply
