const inputBox = document.getElementById("input");
const button = document.getElementById("start-button");
const codonTable = {
    "UUU": "F",
    "UUC": "F",
    "UUA": "L",
    "UUG": "L",
    "CUU": "L",
    "CUC": "L",
    "CUA": "L",
    "CUG": "L",
    "AUU": "I",
    "AUC": "I",
    "AUA": "I",
    "AUG": "M",
    "GUU": "V",
    "GUC": "V",
    "GUA": "V",
    "GUG": "V",

    "UCU": "S",
    "UCC": "S",
    "UCA": "S",
    "UCG": "S",
    "CCU": "P",
    "CCC": "P",
    "CCA": "P",
    "CCG": "P",
    "ACU": "T",
    "ACC": "T",
    "ACA": "T",
    "ACG": "T",
    "GCU": "A",
    "GCC": "A",
    "GCA": "A",
    "GCG": "A",

    "UAU": "Y",
    "UAC": "Y",
    "UAA": "*",
    "UAG": "*",
    "CAU": "H",
    "CAC": "H",
    "CAA": "Q",
    "CAG": "Q",
    "AAU": "N",
    "AAC": "N",
    "AAA": "K",
    "AAG": "K",
    "GAU": "D",
    "GAC": "D",
    "GAA": "E",
    "GAG": "E",

    "UGU": "C",
    "UGC": "C",
    "UGA": "*",
    "UGG": "W",
    "CGU": "R",
    "CGC": "R",
    "CGA": "R",
    "CGG": "R",
    "AGU": "S",
    "AGC": "S",
    "AGA": "R",
    "AGG": "R",
    "GGU": "G",
    "GGC": "G",
    "GGA": "G",
    "GGG": "G"
};
button.addEventListener("click", () => {
    var input = inputBox.value.toUpperCase().replace(/\s/g, "");

    if(input.length==0 || !/^[ATCG]+$/.test(input)){
        alert("Please enter a valid DNA sequence");
        return;
    }

    const statistics = sequenceStatistics(input);
    const conversion = sequenceConversion(input);
    const translation = sixFrameTranslation(input);
    const orfs = sixFrameORFAnalysis(input);

    displayStatistics(statistics);
});

function sequenceStatistics(sequence){
    var length = sequence.length;
    var aCount = 0;
    var tCount = 0;
    var gCount = 0;
    var cCount = 0;

    for(let i = 0; i<sequence.length; i++){
        if(sequence.substring(i, i+1)==="A"){
            aCount++;
        }else if(sequence.substring(i, i+1)==="T"){
            tCount++;
        }else if(sequence.substring(i, i+1)==="G"){
            gCount++;
        }else{
            cCount++;
        }
        
    }



    var gcContent = Math.round(((cCount + gCount) / length) * 1000) / 10;
    var atContent = 100-gcContent;

    return{
        length: length,
        adenineCount: aCount,
        thymineCount: tCount,
        guanineCount: gCount,
        cytosineCount: cCount,
        gcContent: gcContent,
        atContent: atContent
    }
}

    


function sequenceConversion(sequence){
    var comp = "";
    var reverseComp = "";
    var rnaSequence = "";
    for(let i = 0; i<sequence.length; i++){
        if(sequence[i]==="A"){
            comp+="T";
        }else if(sequence[i]==="T"){
            comp+="A";
        }else if(sequence[i]==="G"){
            comp+="C";
        }else{
            comp+="G";
        }
    }
    for(let i = 0; i<sequence.length; i++){
        if(sequence[i]==="T"){
            rnaSequence+="U";
        }else{
            rnaSequence += sequence[i];
        }
    }

    for(let i = sequence.length-1; i>=0; i--){
        reverseComp+=comp[i];
    }

    return {
        complement: comp,
        reverseComplement: reverseComp,
        rnaSequence: rnaSequence
    }
}

function proteinTranslation(sequence){
    const rna = sequenceConversion(sequence).rnaSequence;
    let proteinSequence = "";
    for(let i = 0; i+2<rna.length; i=i+3){
        proteinSequence+=codonTable[rna.substring(i, i+3)];
    }

    return proteinSequence;
}

function sixFrameTranslation(sequence){
    const frame1 = proteinTranslation(sequence);
    const frame2 = proteinTranslation(sequence.substring(1));
    const frame3 = proteinTranslation(sequence.substring(2));
    const reverse = sequenceConversion(sequence).reverseComplement;
    const revFrame1 = proteinTranslation(reverse);
    const revFrame2 = proteinTranslation(reverse.substring(1));
    const revFrame3 = proteinTranslation(reverse.substring(2));
    return{
        frame1: frame1,
        frame2: frame2,
        frame3: frame3,
        reverseFrame1: revFrame1,
        reverseFrame2: revFrame2,
        reverseFrame3: revFrame3

    }

}

function orfAnalysis(sequence,frame = 0){
    const orfs = [];
    const stopCodons = ["TAA", "TAG", "TGA"];
    let startIndex= -1;
    let endIndex = -1;
    let length = 0;

    for(let i = frame; i+2<sequence.length; i=i+3){
        const codon = sequence.substring(i, i+3);
        if(codon==="ATG" && startIndex===-1){
            startIndex=i;
        }

        if(stopCodons.includes(codon) && startIndex !== -1){
            endIndex=i+2;
            length= endIndex-startIndex+1;
            let updatedSequence = sequence.substring(startIndex, endIndex+1);
            orfs.push({
                start: startIndex,
                end: endIndex,
                length: length,
                sequence: updatedSequence,
                protein: proteinTranslation(updatedSequence)
            });
            startIndex=-1;
            endIndex=-1;
        }

        
    }
    

    return orfs;
}

function sixFrameORFAnalysis(sequence){
    let frame1 = orfAnalysis(sequence, 0);
    let frame2 = orfAnalysis(sequence, 1);
    let frame3 = orfAnalysis(sequence, 2);
    let revFrame1 = convertReverseCoordinates(orfAnalysis(sequenceConversion(sequence).reverseComplement, 0), sequence.length);
    let revFrame2 = convertReverseCoordinates(orfAnalysis(sequenceConversion(sequence).reverseComplement, 1), sequence.length);
    let revFrame3 = convertReverseCoordinates(orfAnalysis(sequenceConversion(sequence).reverseComplement, 2), sequence.length);

    return{
        frame1:frame1,
        frame2:frame2,
        frame3:frame3,
        reverseFrame1:revFrame1,
        reverseFrame2:revFrame2,
        reverseFrame3:revFrame3
    }
}

function convertReverseCoordinates(orfs, sequenceLength){
    let updatedORFS=[];
    for(let i = 0; i<orfs.length; i++){
        updatedORFS.push({
            start: sequenceLength -1-orfs[i].start,
            end: sequenceLength-1-orfs[i].end,
            length: orfs[i].length,
            sequence: orfs[i].sequence,
            protein: orfs[i].protein
        })

    }

    return updatedORFS;
}

function displayStatistics(statistics){
    let statisticsDiv = document.getElementById("statistics");
    statisticsDiv.innerHTML = `
    <h2>Sequence Statistics</h2>
    <p>Sequence Length: ${statistics.length} bp</p>
    <p>Adenine Count: ${statistics.adenineCount}</p>
    <p>Thymine Count: ${statistics.thymineCount}</p>
    <p>Guanine Count: ${statistics.guanineCount}</p>
    <p>Cytosine Count: ${statistics.cytosineCount}</p>
    <p>AT Content (%): ${statistics.atContent}</p>
    <p>GC Content (%): ${statistics.gcContent}</p>
    `;


}